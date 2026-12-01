#ifndef VARIETAS_CODEGEN_F4_HPP
#define VARIETAS_CODEGEN_F4_HPP

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "varietas/codegen/prime_field.hpp"
#include "varietas/core/config.hpp"
#include "varietas/core/ideal/buchberger.hpp"
#include "varietas/core/monomial.hpp"
#include "varietas/core/polynomial.hpp"

namespace varietas {

// Faugère's F4 over Z/p.
//
// Buchberger reduces one S-polynomial at a time, and each reduction is a walk
// through polynomials term by term, finding a divisor, scaling it, merging it
// in. F4 does the same arithmetic in bulk. It takes every pending pair of the
// lowest sugar degree at once, collects every multiple of a basis element that
// reducing them could call on (the symbolic preprocessing), writes the lot as
// the rows of one sparse matrix whose columns are the monomials in decreasing
// order, and row-reduces it. The rows whose leading monomial no basis element
// divides are the new basis elements, and the rows that vanish are the
// reductions to zero, found without anyone having asked which pairs they were.
//
// Over a prime field below 2^31 a row operation is a loop over machine words,
// which is what makes the matrix form pay: the reconstruction
// (varietas/codegen/reconstruct.hpp) computes one saturated basis per sample,
// hundreds of times per prime, and every one of them is over Z/p.
//
// The pairs are pruned by the criteria of Gebauer and Möller, which subsume
// both of Buchberger's: a pair is dropped when a third element certifies in
// advance that its S-polynomial reduces to zero.
//
// The result is the reduced Gröbner basis, so it is the same object Buchberger
// computes, element for element; nothing downstream can tell which algorithm
// produced it, and the tests check that it cannot.
//
// A run can also be recorded and replayed modulo another prime (f4::trace,
// below). The images of one ideal modulo different primes are computed by the
// same steps for all but finitely many primes, and most of a run is spent
// deciding what those steps are: selecting pairs, the symbolic preprocessing,
// and reducing the rows that turn out to vanish, which on a six-joint arm are
// nearly half of the rows reduced. A replay does only the reductions that
// produced a basis element, and checks as it goes that each produces the
// element it produced before, falling back to a full run where one does not.
namespace f4 {

namespace detail {

using word = residue::word;
// A coefficient as it is stored: below p, and p is below 2^31, so a word of
// half the width holds it, and the rows that are read over and over during a
// reduction take half the memory traffic.
using value = std::uint32_t;

template <std::size_t N>
struct monomial_hash {
  std::size_t operator()(const monomial<N>& m) const noexcept {
    std::size_t h = 1469598103934665603ull;
    for (std::size_t i = 0; i < N; ++i) {
      h = (h ^ m[i]) * 1099511628211ull;
    }
    return h;
  }
};

// A divisibility mask: for each variable a few bits, bit k set when the
// exponent exceeds k. If a divides b every bit of a's mask is set in b's, so a
// mask with a bit b's lacks rejects a divisor in one instruction, which is
// most of the questions the symbolic preprocessing asks.
template <std::size_t N>
std::uint64_t divisibility_mask(const monomial<N>& m) noexcept {
  constexpr std::size_t per = N == 0 ? 1 : (64 / N < 1 ? 1 : 64 / N);
  constexpr std::size_t bits = per > 8 ? 8 : per;
  std::uint64_t mask = 0;
  for (std::size_t v = 0; v < N && v * bits < 64; ++v) {
    const std::size_t e = m[v] < bits ? m[v] : bits;
    mask |= ((std::uint64_t{1} << e) - 1) << (v * bits);
  }
  return mask;
}

// A basis element, monic, its terms in decreasing order.
template <std::size_t N>
struct element {
  std::vector<monomial<N>> monomials;
  std::vector<value> coefficients;
  unsigned sugar = 0;
  bool redundant = false;

  const monomial<N>& leading() const { return monomials.front(); }
};

template <std::size_t N>
struct critical_pair {
  std::uint32_t i;
  std::uint32_t j;
  monomial<N> lcm;
  unsigned sugar;
};

// A row before it has columns: a basis element times a monomial.
template <std::size_t N>
struct row_spec {
  std::uint32_t element;
  monomial<N> multiplier;
};

template <std::size_t N>
struct row_spec_hash {
  std::size_t operator()(const row_spec<N>& r) const noexcept {
    return monomial_hash<N>()(r.multiplier) * 31u + r.element;
  }
};

template <std::size_t N>
bool operator==(const row_spec<N>& a, const row_spec<N>& b) noexcept {
  return a.element == b.element && a.multiplier == b.multiplier;
}

// A row of the matrix as the reduction reads it. A row that is a basis
// element times a monomial has columns of its own and the element's
// coefficients, which every multiple of that element shares rather than
// copies.
struct row_view {
  const std::uint32_t* columns;  // increasing, that is decreasing monomials
  const value* values;
  std::size_t length;
};

// A row the reduction produced, which owns its storage.
struct owned_row {
  std::vector<std::uint32_t> columns;
  std::vector<value> values;

  row_view view() const { return row_view{columns.data(), values.data(), columns.size()}; }
};

// One round of a recorded run: its rows, each a basis element on columns that
// are already numbered in decreasing order, the pivot each column started
// with, and the rows whose reduction produced an element, in the order they
// were reduced, with the columns of what they produced.
template <std::size_t N>
struct round_record {
  std::vector<std::uint32_t> elements;
  std::vector<std::size_t> row_offsets;  // row r is positions[offsets[r], offsets[r + 1])
  std::vector<std::uint32_t> positions;
  std::vector<std::int64_t> pivot;
  std::vector<monomial<N>> columns;  // the monomial at each position
  std::vector<std::uint32_t> reduced;
  std::vector<std::vector<std::uint32_t>> produced;
};

struct run_record_base {
  virtual ~run_record_base() = default;
};

// A whole run: the supports of the generators it started from, its rounds,
// and the elements that were not made redundant by the end.
template <std::size_t N, class Order>
struct run_record : run_record_base {
  std::vector<std::vector<monomial<N>>> generators;
  std::vector<round_record<N>> rounds;
  std::vector<std::uint32_t> kept;
};

// The reduction of one row by the pivots, in a dense accumulator held below
// p^2 so that a product can be added without reducing it first. A pivot is an
// index into `rows`, which holds the rows of the matrix and then those
// produced so far. The pivots are monic; the result is made monic. False when
// the row reduces to zero.
inline bool reduce_row(const row_view& source, const std::vector<row_view>& rows,
                       const std::vector<std::int64_t>& pivot, std::vector<word>& dense,
                       word p, owned_row& out) {
  const word p2 = p * p;
  const std::size_t width = dense.size();
  for (std::size_t k = 0; k < source.length; ++k) {
    dense[source.columns[k]] = source.values[k];
  }
  out.columns.clear();
  out.values.clear();
  for (std::uint32_t c = source.columns[0]; c < width; ++c) {
    if (dense[c] == 0) {
      continue;
    }
    const word v = dense[c] % p;
    dense[c] = 0;
    if (v == 0) {
      continue;
    }
    const std::int64_t pr = pivot[c];
    if (pr < 0) {
      out.columns.push_back(c);
      out.values.push_back(static_cast<value>(v));
      continue;
    }
    const row_view& by = rows[static_cast<std::size_t>(pr)];
    const word factor = p - v;
    for (std::size_t k = 1; k < by.length; ++k) {
      word& slot = dense[by.columns[k]];
      slot += factor * by.values[k];
      if (slot >= p2) {
        slot -= p2;
      }
    }
  }
  if (out.columns.empty()) {
    return false;
  }
  const word inverse = residue::inverse_of(out.values.front());
  for (value& v : out.values) {
    v = static_cast<value>(v * inverse % p);
  }
  return true;
}

template <std::size_t N, class Order>
class engine {
 public:
  using mono = monomial<N>;
  using poly = polynomial<residue, N, Order>;

  explicit engine(buchberger_statistics* statistics, run_record<N, Order>* record = nullptr)
      : p_(residue::prime()), statistics_(statistics), record_(record) {}

  // False when the ideal is the whole ring, which is found as soon as a constant
  // turns up and needs no further work.
  bool run(const std::vector<poly>& generators) {
    for (const poly& f : generators) {
      if (f.is_zero()) {
        continue;
      }
      element<N> e;
      const residue inverse = coefficient_traits<residue>::inverse(f.leading_coefficient());
      for (const auto& t : f.terms()) {
        e.monomials.push_back(t.mon);
        e.coefficients.push_back(static_cast<value>((t.coeff * inverse).value()));
      }
      e.sugar = f.degree();
      if (e.leading().is_one()) {
        return false;
      }
      if (record_ != nullptr) {
        record_->generators.push_back(e.monomials);
      }
      insert(std::move(e));
    }
    while (!pairs_.empty()) {
      if (!round()) {
        return false;
      }
    }
    if (record_ != nullptr) {
      for (std::uint32_t k = 0; k < basis_.size(); ++k) {
        if (!basis_[k].redundant) {
          record_->kept.push_back(k);
        }
      }
    }
    return true;
  }

  // The recorded run again, modulo the prime now selected. False as soon as
  // it departs from the record: a generator or a produced element with other
  // monomials than before, which is what a prime unlucky for this ideal shows
  // as, and the caller then computes the basis in full.
  bool replay(const run_record<N, Order>& record, const std::vector<poly>& generators) {
    std::size_t g = 0;
    for (const poly& f : generators) {
      if (f.is_zero()) {
        continue;
      }
      if (g == record.generators.size() || f.size() != record.generators[g].size()) {
        return false;
      }
      element<N> e;
      const residue inverse = coefficient_traits<residue>::inverse(f.leading_coefficient());
      std::size_t k = 0;
      for (const auto& t : f.terms()) {
        if (t.mon != record.generators[g][k++]) {
          return false;
        }
        e.monomials.push_back(t.mon);
        e.coefficients.push_back(static_cast<value>((t.coeff * inverse).value()));
      }
      basis_.push_back(std::move(e));
      ++g;
    }
    if (g != record.generators.size()) {
      return false;
    }

    std::vector<word> dense;
    std::vector<row_view> rows;
    for (const round_record<N>& round : record.rounds) {
      const std::size_t count = round.elements.size();
      rows.clear();
      rows.reserve(count + round.reduced.size());
      for (std::size_t r = 0; r < count; ++r) {
        const element<N>& e = basis_[round.elements[r]];
        const std::size_t begin = round.row_offsets[r];
        if (round.row_offsets[r + 1] - begin != e.coefficients.size()) {
          return false;
        }
        rows.push_back(row_view{round.positions.data() + begin, e.coefficients.data(),
                                e.coefficients.size()});
      }
      std::vector<std::int64_t> pivot = round.pivot;
      dense.assign(round.columns.size(), 0);
      std::vector<owned_row> produced;
      produced.reserve(round.reduced.size());
      owned_row out;
      for (std::size_t k = 0; k < round.reduced.size(); ++k) {
        if (!reduce_row(rows[round.reduced[k]], rows, pivot, dense, p_, out) ||
            out.columns != round.produced[k]) {
          return false;
        }
        pivot[out.columns.front()] = static_cast<std::int64_t>(rows.size());
        produced.push_back(out);
        rows.push_back(produced.back().view());
      }
      for (const owned_row& row : produced) {
        element<N> e;
        e.monomials.reserve(row.columns.size());
        for (const std::uint32_t c : row.columns) {
          e.monomials.push_back(round.columns[c]);
        }
        e.coefficients = row.values;
        basis_.push_back(std::move(e));
      }
    }
    for (element<N>& e : basis_) {
      e.redundant = true;
    }
    for (const std::uint32_t k : record.kept) {
      basis_[k].redundant = false;
    }
    return true;
  }

  std::vector<poly> basis() const {
    std::vector<poly> out;
    for (const element<N>& e : basis_) {
      if (e.redundant) {
        continue;
      }
      std::vector<typename poly::term> terms;
      terms.reserve(e.monomials.size());
      for (std::size_t k = 0; k < e.monomials.size(); ++k) {
        terms.push_back({e.monomials[k], residue::raw(e.coefficients[k])});
      }
      out.emplace_back(std::move(terms));
    }
    return out;
  }

 private:
  void count(std::size_t buchberger_statistics::*field, std::size_t n = 1) {
    if (statistics_ != nullptr) {
      statistics_->*field += n;
    }
  }

  // The update of Gebauer and Möller, as Becker and Weispfenning give it, for a
  // new element h: the pairs h forms that survive, then the old pairs h makes
  // redundant removed, then the old elements h makes redundant marked.
  void insert(element<N> h) {
    const std::uint32_t hi = static_cast<std::uint32_t>(basis_.size());
    const mono& lh = h.leading();

    std::vector<critical_pair<N>> formed;
    for (std::uint32_t g = 0; g < hi; ++g) {
      if (basis_[g].redundant) {
        continue;
      }
      const element<N>& e = basis_[g];
      const mono l = mono::lcm(lh, e.leading());
      const unsigned sugar = std::max(h.sugar + l.degree() - lh.degree(),
                                      e.sugar + l.degree() - e.leading().degree());
      formed.push_back(critical_pair<N>{g, hi, l, sugar});
    }
    count(&buchberger_statistics::pairs_generated, formed.size());

    const auto coprime = [&](const critical_pair<N>& c) {
      return c.lcm.degree() == lh.degree() + basis_[c.i].leading().degree();
    };

    // A pair (h, g1) goes when another (h, g2) has an lcm properly dividing its
    // own, or an equal one and comes first; a coprime pair is kept for this
    // step, since it may be the one that removes others, and dropped after.
    std::vector<critical_pair<N>> kept;
    for (std::size_t a = 0; a < formed.size(); ++a) {
      const critical_pair<N>& c = formed[a];
      if (coprime(c)) {
        kept.push_back(c);
        continue;
      }
      bool dominated = false;
      for (std::size_t b = 0; b < formed.size() && !dominated; ++b) {
        if (b == a || !mono::divides(formed[b].lcm, c.lcm)) {
          continue;
        }
        dominated = formed[b].lcm != c.lcm || b < a;
      }
      if (dominated) {
        count(&buchberger_statistics::pairs_discarded_chain);
      } else {
        kept.push_back(c);
      }
    }

    // Old pairs whose lcm h's leading monomial divides, and which h would
    // reduce through, are covered by the two pairs h forms with their ends.
    std::vector<critical_pair<N>> old;
    old.reserve(pairs_.size());
    for (const critical_pair<N>& c : pairs_) {
      if (mono::divides(lh, c.lcm) && mono::lcm(basis_[c.i].leading(), lh) != c.lcm &&
          mono::lcm(basis_[c.j].leading(), lh) != c.lcm) {
        count(&buchberger_statistics::pairs_discarded_chain);
        continue;
      }
      old.push_back(c);
    }
    pairs_ = std::move(old);
    for (const critical_pair<N>& c : kept) {
      if (coprime(c)) {
        count(&buchberger_statistics::pairs_discarded_coprime);
      } else {
        pairs_.push_back(c);
      }
    }

    for (element<N>& e : basis_) {
      if (!e.redundant && mono::divides(lh, e.leading())) {
        e.redundant = true;
      }
    }
    active_.erase(std::remove_if(active_.begin(), active_.end(),
                                 [&](const active_element& a) { return basis_[a.index].redundant; }),
                  active_.end());
    active_.push_back(active_element{hi, divisibility_mask(lh), h.monomials.size()});
    basis_.push_back(std::move(h));
  }

  // A basis element whose leading monomial divides m, the shortest of them.
  std::int64_t reducer_for(const mono& m) const {
    const std::uint64_t mask = divisibility_mask(m);
    std::int64_t best = -1;
    std::size_t shortest = 0;
    for (const active_element& a : active_) {
      if ((a.mask & ~mask) != 0 || (best >= 0 && a.length >= shortest) ||
          !mono::divides(basis_[a.index].leading(), m)) {
        continue;
      }
      best = static_cast<std::int64_t>(a.index);
      shortest = a.length;
    }
    return best;
  }

  bool round() {
    // The pairs of least sugar, all of them.
    unsigned lowest = pairs_.front().sugar;
    for (const critical_pair<N>& c : pairs_) {
      lowest = std::min(lowest, c.sugar);
    }
    std::vector<critical_pair<N>> selected;
    std::vector<critical_pair<N>> rest;
    for (const critical_pair<N>& c : pairs_) {
      (c.sugar == lowest ? selected : rest).push_back(c);
    }
    pairs_ = std::move(rest);

    // Rows: both halves of every selected pair, each multiple once.
    std::vector<row_spec<N>> specs;
    std::vector<std::vector<std::uint32_t>> row_columns;  // in first-seen numbering
    std::vector<bool> is_reducer;
    std::unordered_set<row_spec<N>, row_spec_hash<N>> seen;
    std::unordered_map<mono, std::uint32_t, monomial_hash<N>> column_of;
    std::vector<mono> columns;
    std::vector<bool> done;  // a column that already has a row leading there
    std::vector<std::uint32_t> pending;

    const auto add_monomial = [&](const mono& m) -> std::uint32_t {
      const auto [it, fresh] = column_of.emplace(m, static_cast<std::uint32_t>(columns.size()));
      if (fresh) {
        columns.push_back(m);
        done.push_back(false);
        pending.push_back(it->second);
      }
      return it->second;
    };
    const auto add_row = [&](std::uint32_t g, const mono& u, bool reducer) {
      row_spec<N> spec{g, u};
      if (!seen.insert(spec).second) {
        return;
      }
      specs.push_back(spec);
      is_reducer.push_back(reducer);
      std::vector<std::uint32_t> ids;
      ids.reserve(basis_[g].monomials.size());
      for (const mono& m : basis_[g].monomials) {
        ids.push_back(add_monomial(m * u));
      }
      row_columns.push_back(std::move(ids));
    };

    for (const critical_pair<N>& c : selected) {
      add_row(c.i, mono::divide(c.lcm, basis_[c.i].leading()), false);
      add_row(c.j, mono::divide(c.lcm, basis_[c.j].leading()), false);
      done[column_of.at(c.lcm)] = true;
    }

    // Symbolic preprocessing: every monomial some basis element can reduce gets
    // one reducing row, whose own monomials may call for more.
    while (!pending.empty()) {
      const std::uint32_t col = pending.back();
      pending.pop_back();
      if (done[col]) {
        continue;
      }
      done[col] = true;
      const mono m = columns[col];
      const std::int64_t g = reducer_for(m);
      if (g >= 0) {
        const auto gi = static_cast<std::uint32_t>(g);
        add_row(gi, mono::divide(m, basis_[gi].leading()), true);
      }
    }

    // Columns in decreasing order.
    const std::size_t width = columns.size();
    std::vector<std::uint32_t> order(width);
    for (std::uint32_t c = 0; c < width; ++c) {
      order[c] = c;
    }
    std::sort(order.begin(), order.end(), [&](std::uint32_t a, std::uint32_t b) {
      return Order::compare(columns[a], columns[b]) > 0;
    });
    std::vector<std::uint32_t> position(width);
    for (std::uint32_t k = 0; k < width; ++k) {
      position[order[k]] = k;
    }

    // Multiplying by a monomial preserves the order, so each row's columns
    // come out already increasing. They are kept end to end in one array.
    const std::size_t height = specs.size();
    std::vector<std::size_t> offsets;
    offsets.reserve(height + 1);
    offsets.push_back(0);
    std::vector<std::uint32_t> positions;
    for (std::size_t r = 0; r < height; ++r) {
      for (const std::uint32_t c : row_columns[r]) {
        positions.push_back(position[c]);
      }
      offsets.push_back(positions.size());
    }
    row_columns.clear();
    std::vector<row_view> rows;
    rows.reserve(height);
    for (std::size_t r = 0; r < height; ++r) {
      const element<N>& e = basis_[specs[r].element];
      rows.push_back(row_view{positions.data() + offsets[r], e.coefficients.data(),
                              e.coefficients.size()});
    }

    // A pivot per leading column: every reducer, and for each lcm the
    // shortest of the rows leading there. The others are what get reduced.
    std::vector<std::int64_t> pivot(width, -1);
    for (std::size_t r = 0; r < height; ++r) {
      if (is_reducer[r]) {
        pivot[rows[r].columns[0]] = static_cast<std::int64_t>(r);
      }
    }
    std::vector<std::size_t> to_reduce;
    for (std::size_t r = 0; r < height; ++r) {
      if (is_reducer[r]) {
        continue;
      }
      std::int64_t& slot = pivot[rows[r].columns[0]];
      if (slot < 0) {
        slot = static_cast<std::int64_t>(r);
      } else if (rows[r].length < rows[static_cast<std::size_t>(slot)].length) {
        to_reduce.push_back(static_cast<std::size_t>(slot));
        slot = static_cast<std::int64_t>(r);
      } else {
        to_reduce.push_back(r);
      }
    }
    count(&buchberger_statistics::pairs_reduced, to_reduce.size());

    round_record<N>* recording = nullptr;
    if (record_ != nullptr) {
      record_->rounds.emplace_back();
      recording = &record_->rounds.back();
      recording->elements.reserve(height);
      for (std::size_t r = 0; r < height; ++r) {
        recording->elements.push_back(specs[r].element);
      }
      recording->row_offsets = offsets;
      recording->positions = positions;
      recording->pivot = pivot;
      recording->columns.reserve(width);
      for (std::size_t k = 0; k < width; ++k) {
        recording->columns.push_back(columns[order[k]]);
      }
    }

    std::vector<word> dense(width, 0);
    std::vector<owned_row> produced;
    produced.reserve(to_reduce.size());
    rows.reserve(height + to_reduce.size());
    std::sort(to_reduce.begin(), to_reduce.end(), [&](std::size_t a, std::size_t b) {
      return rows[a].columns[0] < rows[b].columns[0];
    });
    owned_row out;
    for (const std::size_t r : to_reduce) {
      if (!reduce_row(rows[r], rows, pivot, dense, p_, out)) {
        count(&buchberger_statistics::reductions_to_zero);
        continue;
      }
      if (recording != nullptr) {
        recording->reduced.push_back(static_cast<std::uint32_t>(r));
        recording->produced.push_back(out.columns);
      }
      pivot[out.columns.front()] = static_cast<std::int64_t>(rows.size());
      produced.push_back(out);
      rows.push_back(produced.back().view());
    }

    for (const owned_row& row : produced) {
      element<N> e;
      e.sugar = lowest;
      e.monomials.reserve(row.columns.size());
      for (const std::uint32_t c : row.columns) {
        e.monomials.push_back(columns[order[c]]);
      }
      e.coefficients = row.values;
      if (e.leading().is_one()) {
        return false;
      }
      insert(std::move(e));
    }
    return true;
  }

  // The elements not made redundant, with what the search for a reducer needs
  // of each, kept together so that the search walks one array.
  struct active_element {
    std::uint32_t index;
    std::uint64_t mask;
    std::size_t length;
  };

  word p_;
  buchberger_statistics* statistics_;
  run_record<N, Order>* record_;
  std::vector<element<N>> basis_;
  std::vector<active_element> active_;
  std::vector<critical_pair<N>> pairs_;
};

}  // namespace detail

// The runs of F4 one computation makes, recorded modulo one prime to be
// replayed modulo others.
//
namespace detail {
struct trace_access;
}

// A trace is filled in a trace_scope that records, and read in scopes that
// replay, any number of them at once on different threads, since a replay
// only reads it. Each call to F4 in a scope takes the next run of the trace,
// so a computation that calls F4 more than once replays each call from its
// own record, provided it makes the same calls in the same order.
class trace {
 public:
  bool empty() const { return runs_.empty(); }

 private:
  friend class trace_scope;
  friend struct detail::trace_access;

  // Null where the recorded run found the unit ideal, which is not replayed.
  std::vector<std::shared_ptr<const detail::run_record_base>> runs_;
};

enum class tracing { record, replay };

// For as long as it lives, every run of F4 on this thread records into the
// trace, replacing what it held, or replays from it. A replay that departs
// from its record, or finds none of the right shape, computes the basis in
// full instead, so the bases a scope returns are the same either way, and
// replayed() says whether every one was replayed.
class trace_scope {
 public:
  trace_scope(trace& t, tracing mode) : trace_(t), mode_(mode), outer_(current()) {
    if (mode_ == tracing::record) {
      trace_.runs_.clear();
    }
    current() = this;
  }
  ~trace_scope() { current() = outer_; }
  trace_scope(const trace_scope&) = delete;
  trace_scope& operator=(const trace_scope&) = delete;

  bool replayed() const { return mode_ == tracing::replay && !departed_; }

 private:
  friend struct detail::trace_access;

  static trace_scope*& current() {
    thread_local trace_scope* scope = nullptr;
    return scope;
  }

  trace& trace_;
  tracing mode_;
  trace_scope* outer_;
  std::size_t next_ = 0;
  bool departed_ = false;
};

namespace detail {

// What basis() needs of the scope it runs in.
struct trace_access {
  static trace_scope* scope() { return trace_scope::current(); }
  static bool replaying(const trace_scope& s) { return s.mode_ == tracing::replay; }
  static bool recording(const trace_scope& s) { return s.mode_ == tracing::record; }

  // The next recorded run, if it is one of this shape.
  template <std::size_t N, class Order>
  static const run_record<N, Order>* next(trace_scope& s) {
    const std::size_t index = s.next_++;
    const auto& runs = s.trace_.runs_;
    return index < runs.size() ? dynamic_cast<const run_record<N, Order>*>(runs[index].get())
                               : nullptr;
  }
  static void depart(trace_scope& s) { s.departed_ = true; }
  static void keep(trace_scope& s, std::shared_ptr<const run_record_base> run) {
    s.trace_.runs_.push_back(std::move(run));
  }
};

}  // namespace detail

// A Gröbner basis of the ideal the generators span, over the prime currently
// selected, not necessarily reduced. {1} when the ideal is the whole ring.
template <std::size_t N, class Order>
std::vector<polynomial<residue, N, Order>> basis(
    const std::vector<polynomial<residue, N, Order>>& generators,
    buchberger_statistics* statistics = nullptr) {
  using access = detail::trace_access;
  using record_type = detail::run_record<N, Order>;
  trace_scope* scope = access::scope();

  if (scope != nullptr && access::replaying(*scope)) {
    if (const record_type* record = access::next<N, Order>(*scope)) {
      detail::engine<N, Order> replay(nullptr);
      if (replay.replay(*record, generators)) {
        return replay.basis();
      }
    }
    access::depart(*scope);
  }

  std::shared_ptr<record_type> record;
  if (scope != nullptr && access::recording(*scope)) {
    record = std::make_shared<record_type>();
  }
  detail::engine<N, Order> run(statistics, record.get());
  const bool proper = run.run(generators);
  if (record != nullptr) {
    access::keep(*scope, proper ? std::move(record) : nullptr);
  }
  if (!proper) {
    return {polynomial<residue, N, Order>::constant(residue::raw(1))};
  }
  return run.basis();
}

}  // namespace f4

// Every Gröbner basis over Z/p is computed by F4, through the engine hook in
// varietas/core/ideal/buchberger.hpp.
template <>
struct groebner_engine<residue> {
  template <std::size_t N, class Order>
  static std::vector<polynomial<residue, N, Order>> basis(
      const std::vector<polynomial<residue, N, Order>>& generators,
      buchberger_statistics* statistics) {
    return f4::basis(generators, statistics);
  }
};

}  // namespace varietas

#endif
