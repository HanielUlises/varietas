#ifndef VARIETAS_CODEGEN_COMPONENTS_HPP
#define VARIETAS_CODEGEN_COMPONENTS_HPP

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <random>
#include <type_traits>
#include <utility>
#include <vector>

#include "varietas/codegen/decompose.hpp"
#include "varietas/codegen/factor.hpp"
#include "varietas/codegen/modular_gcd.hpp"
#include "varietas/codegen/rational.hpp"
#include "varietas/core/ideal/buchberger.hpp"
#include "varietas/core/ideal/dimension.hpp"
#include "varietas/core/ideal/division.hpp"
#include "varietas/core/ideal/saturation.hpp"
#include "varietas/core/monomial.hpp"
#include "varietas/core/order/block.hpp"
#include "varietas/core/order/grevlex.hpp"
#include "varietas/core/polynomial.hpp"

// The irreducible components of a variety over Q.
//
// decompose (varietas/codegen/decompose.hpp) splits a variety along the
// factors of its basis elements, and stops where no basis element factors.
// That misses a component whose presence no single basis element shows: two
// skew lines lie on a quadric that does not factor, and four points can be cut
// out by polynomials none of which factors while the points fall into two
// pairs each defined over Q. Finding those takes a prime decomposition. This
// is one, for the variety rather than the ideal, over Q.
//
// The construction is a projection. Let V(J) have dimension d, and let u be d
// variables the library's dimension count finds independent: no polynomial in
// u alone vanishes on V(J), so some components of V(J) of dimension d lie over
// all of u-space, finitely many points over each general point of it. Take one
// more coordinate t, a linear combination of the other variables with random
// coefficients. The image of those components in the (d + 1)-dimensional space
// of (u, t) is a hypersurface, and its polynomial f is the greatest common
// divisor of the generators of J eliminated down to (u, t). For a general t,
// t takes different values at the points over a general point of u-space, so
// different components have different images, and each image, the image of an
// irreducible variety, is irreducible: the components over u-space correspond
// one to one with the irreducible factors of f over Q.
//
// The component of a factor p is cut out exactly. J + (p) contains it, and
// whatever else J + (p) contains lies over a proper subvariety of u-space.
// Saturating by the leading coefficients h(u) of J + (p)'s Gröbner basis under
// an order that eliminates the other variables before u removes exactly that:
// it keeps the ideal J + (p) generates over the field Q(u), read back over Q,
// whose variety is the component. The rest of V(J) lies over the leading
// coefficients of J itself, V(J) = V(J : h^inf) together with V(J + (h)), and
// J + (h) is decomposed in turn, until nothing is left. What it finds again of
// a component already found, its intersection with h = 0, is dropped at the
// end, by containment of varieties decided by saturation.
//
// Two things are true with high probability rather than certainly. The
// coefficients of t are random, and a t that fails to separate two components
// over a general point of u-space would report their union as one; so every
// component is projected again with fresh coefficients, and split if it
// splits. And the factorisation over Q and the Gröbner bases are exact, so
// nothing else is. Over Q means what it says: y^2 - 2x^2 is two planes over
// Q(sqrt 2) and one component here, since neither plane is defined over Q.
//
// What is returned are ideals whose varieties are the components, not the
// prime ideals themselves: the radical is not taken, as nowhere in varietas.
namespace varietas {

struct component_statistics {
  std::size_t rounds = 0;         // projections taken
  std::size_t factorisations = 0;  // images factored
  std::size_t components = 0;      // candidate components cut out
  std::size_t resplit = 0;         // candidates a second projection split
  std::size_t redundant = 0;       // found again inside another, dropped
};

struct component_options {
  // Seed and range of the coefficients of the projections' last coordinate.
  std::uint64_t seed = 20261202u;
  int range = 9;
  // Whether every component is projected a second time to confirm it.
  bool confirm = true;
};

template <std::size_t N, class Order>
struct variety_component {
  // A reduced Gröbner basis under Order whose variety is the component.
  std::vector<polynomial<rational, N, Order>> basis;
  affine_dimension<N> dimension;
};

namespace components_detail {

template <std::size_t N>
using split_order_variables = std::array<std::size_t, N>;

// The polynomial with its variables renumbered, new variable i being old
// variable from[i], under another order.
template <class Target, std::size_t N, class Order>
polynomial<rational, N, Target> renumber(const polynomial<rational, N, Order>& p,
                                         const std::array<std::size_t, N>& from) {
  using target = polynomial<rational, N, Target>;
  std::vector<typename target::term> terms;
  terms.reserve(p.size());
  for (const auto& t : p.terms()) {
    std::array<typename monomial<N>::exponent_type, N> e{};
    for (std::size_t i = 0; i < N; ++i) {
      e[i] = t.mon[from[i]];
    }
    terms.push_back(typename target::term{monomial<N>(e), t.coeff});
  }
  return target(std::move(terms));
}

// The inverse renumbering of `from`.
template <std::size_t N>
std::array<std::size_t, N> inverse(const std::array<std::size_t, N>& from) {
  std::array<std::size_t, N> to{};
  for (std::size_t i = 0; i < N; ++i) {
    to[from[i]] = i;
  }
  return to;
}

// The variables marked first, in order, then the rest, in order.
template <std::size_t N>
std::array<std::size_t, N> marked_first(const std::array<bool, N>& marked, std::size_t& count) {
  std::array<std::size_t, N> from{};
  count = 0;
  for (std::size_t i = 0; i < N; ++i) {
    if (marked[i]) {
      from[count++] = i;
    }
  }
  std::size_t next = count;
  for (std::size_t i = 0; i < N; ++i) {
    if (!marked[i]) {
      from[next++] = i;
    }
  }
  return from;
}

// Calls f with std::integral_constant<std::size_t, split> for split in
// [1, N - 1], the block sizes the orders below are instantiated for.
template <std::size_t N, std::size_t Split = 1, class F>
decltype(auto) with_split(std::size_t split, F&& f) {
  if constexpr (Split + 1 >= N) {
    VARIETAS_ASSERT(split == Split);
    return f(std::integral_constant<std::size_t, Split>{});
  } else {
    if (split == Split) {
      return f(std::integral_constant<std::size_t, Split>{});
    }
    return with_split<N, Split + 1>(split, std::forward<F>(f));
  }
}

// Generators of the ideal of `generators` intersected with the polynomials in
// the variables not marked.
template <std::size_t N, class Order>
std::vector<polynomial<rational, N, Order>> eliminate(
    const std::vector<polynomial<rational, N, Order>>& generators,
    const std::array<bool, N>& marked) {
  std::size_t count = 0;
  const auto from = marked_first(marked, count);
  if (count == 0) {
    return groebner_basis(generators);
  }
  VARIETAS_ASSERT(count < N);
  const auto back = inverse(from);
  return with_split<N>(count, [&](auto split) {
    constexpr std::size_t E = decltype(split)::value;
    using block = block_order<E, grevlex, grevlex>;
    std::vector<polynomial<rational, N, block>> renumbered;
    for (const auto& g : generators) {
      renumbered.push_back(renumber<block>(g, from));
    }
    std::vector<polynomial<rational, N, Order>> out;
    for (const auto& g : groebner_basis(renumbered)) {
      bool free = true;
      for (const auto& t : g.terms()) {
        for (std::size_t i = 0; i < E && free; ++i) {
          free = t.mon[i] == 0;
        }
      }
      if (free) {
        out.push_back(renumber<Order>(g, back));
      }
    }
    return out;
  });
}

// The leading coefficients, as polynomials in the variables not marked, of the
// Gröbner basis of `generators` under an order that compares the marked
// variables first: distinct, nonconstant, in Order. The ideal the generators
// span over the field of rational functions in the unmarked variables, read
// back over Q, is the saturation by their product.
template <std::size_t N, class Order>
std::vector<polynomial<rational, N, Order>> leading_coefficients(
    const std::vector<polynomial<rational, N, Order>>& generators,
    const std::array<bool, N>& marked) {
  using poly = polynomial<rational, N, Order>;
  std::size_t count = 0;
  const auto from = marked_first(marked, count);
  VARIETAS_ASSERT(count >= 1);
  if (count == N) {
    return {};  // no unmarked variables: the coefficients are constants
  }
  const auto back = inverse(from);
  return with_split<N>(count, [&](auto split) {
    constexpr std::size_t E = decltype(split)::value;
    using block = block_order<E, grevlex, grevlex>;
    std::vector<polynomial<rational, N, block>> renumbered;
    for (const auto& g : generators) {
      renumbered.push_back(renumber<block>(g, from));
    }
    std::vector<poly> out;
    for (const auto& g : groebner_basis(renumbered)) {
      const auto& lead = g.terms().front().mon;
      std::vector<typename polynomial<rational, N, block>::term> terms;
      for (const auto& t : g.terms()) {
        bool same = true;
        for (std::size_t i = 0; i < E && same; ++i) {
          same = t.mon[i] == lead[i];
        }
        if (same) {
          std::array<typename monomial<N>::exponent_type, N> e{};
          for (std::size_t i = E; i < N; ++i) {
            e[i] = t.mon[i];
          }
          terms.push_back({monomial<N>(e), t.coeff});
        }
      }
      const poly h = renumber<Order>(polynomial<rational, N, block>(std::move(terms)), back);
      if (h.degree() > 0 && std::find(out.begin(), out.end(), h) == out.end()) {
        out.push_back(h);
      }
    }
    return out;
  });
}

// p with x_k replaced by `replacement`.
template <std::size_t N, class Order>
polynomial<rational, N, Order> substitute(const polynomial<rational, N, Order>& p, std::size_t k,
                                          const polynomial<rational, N, Order>& replacement) {
  using poly = polynomial<rational, N, Order>;
  std::vector<poly> powers{poly::constant(rational(1))};
  poly out;
  for (const auto& t : p.terms()) {
    const std::size_t e = t.mon[k];
    while (powers.size() <= e) {
      powers.push_back(powers.back() * replacement);
    }
    std::array<typename monomial<N>::exponent_type, N> rest{};
    for (std::size_t i = 0; i < N; ++i) {
      rest[i] = i == k ? 0 : t.mon[i];
    }
    out = out + poly::from_monomial(monomial<N>(rest), t.coeff) * powers[e];
  }
  return out;
}

template <std::size_t N, class Order>
bool in_radical(const polynomial<rational, N, Order>& f,
                const std::vector<polynomial<rational, N, Order>>& generators) {
  return is_unit_ideal(saturate(generators, f));
}

// V(inner) inside V(outer): every generator of outer vanishes on V(inner).
template <std::size_t N, class Order>
bool variety_inside(const std::vector<polynomial<rational, N, Order>>& inner,
                    const std::vector<polynomial<rational, N, Order>>& outer) {
  return std::all_of(outer.begin(), outer.end(), [&](const auto& g) {
    return is_member(g, inner) || in_radical(g, inner);
  });
}

// One projection of V(J): the components of V(J) that lie over all of the
// u-space of a maximal independent set, each as an ideal, and the leading
// coefficients over whose zeros the rest of V(J) lies.
template <std::size_t N, class Order>
struct projection {
  std::vector<std::vector<polynomial<rational, N, Order>>> components;
  std::vector<polynomial<rational, N, Order>> rest;
};

template <std::size_t N, class Order>
projection<N, Order> project(const std::vector<polynomial<rational, N, Order>>& basis,
                             const affine_dimension<N>& dim, std::mt19937_64& random,
                             const component_options& options, component_statistics& counters) {
  using poly = polynomial<rational, N, Order>;
  projection<N, Order> out;
  ++counters.rounds;

  std::array<bool, N> dependent{};
  std::size_t k = N;
  for (std::size_t i = 0; i < N; ++i) {
    dependent[i] = !dim.independent[i];
    if (dependent[i] && k == N) {
      k = i;
    }
  }
  VARIETAS_ASSERT(k < N);

  // t = x_k + sum c_j x_j over the other dependent variables: the
  // coordinates are changed by x_k -> x_k - sum c_j x_j, so that the new x_k
  // is t, and changed back by the opposite substitution.
  std::uniform_int_distribution<int> magnitude(1, options.range);
  std::bernoulli_distribution negative(0.5);
  poly shift;
  for (std::size_t j = 0; j < N; ++j) {
    if (dependent[j] && j != k) {
      const int c = magnitude(random) * (negative(random) ? -1 : 1);
      shift = shift + poly::constant(rational(c)) * poly::variable(j);
    }
  }
  const poly forward = poly::variable(k) - shift;
  const poly backward = poly::variable(k) + shift;
  std::vector<poly> changed;
  for (const auto& g : basis) {
    changed.push_back(substitute(g, k, forward));
  }

  // The image in (u, t): eliminate the other dependent variables.
  std::array<bool, N> others = dependent;
  others[k] = false;
  const auto image = eliminate(changed, others);
  poly f;
  for (const auto& g : image) {
    f = f.is_zero() ? g : modular_gcd(f, g);
  }
  VARIETAS_ASSERT(!f.is_zero());

  // The rest lies over the leading coefficients of J in u, which the change
  // of coordinates does not touch.
  out.rest = leading_coefficients(basis, dependent);

  if (f.degree() == 0) {
    return out;
  }
  ++counters.factorisations;
  for (const auto& [p, multiplicity] : factor(f).factors) {
    (void)multiplicity;
    std::vector<poly> with = changed;
    with.push_back(p);
    const auto h = leading_coefficients(with, dependent);
    std::vector<poly> cut = h.empty() ? groebner_basis(with) : saturate_by_product(with, h);
    if (is_unit_ideal(cut)) {
      continue;
    }
    std::vector<poly> original;
    for (const auto& g : cut) {
      original.push_back(substitute(g, k, backward));
    }
    out.components.push_back(groebner_basis(original));
    ++counters.components;
  }
  return out;
}

}  // namespace components_detail

// The irreducible components of V(I) over Q, I generated by `generators`,
// largest dimension first. An empty variety has none.
template <std::size_t N, class Order>
std::vector<variety_component<N, Order>> irreducible_components(
    const std::vector<polynomial<rational, N, Order>>& generators,
    component_statistics* statistics = nullptr, const component_options& options = {}) {
  using poly = polynomial<rational, N, Order>;
  namespace cd = components_detail;
  component_statistics local;
  component_statistics& counters = statistics != nullptr ? *statistics : local;
  std::mt19937_64 random(options.seed);

  // The split along factors is cheap and leaves smaller ideals to project.
  std::vector<std::vector<poly>> pending;
  for (const auto& piece : decompose(generators)) {
    pending.push_back(piece.basis);
  }

  struct found_component {
    std::vector<poly> basis;
    affine_dimension<N> dimension;
  };
  std::vector<found_component> found;
  // Candidates waiting for the second projection that confirms them.
  std::vector<std::vector<poly>> unconfirmed;

  while (!pending.empty() || !unconfirmed.empty()) {
    const bool confirming = pending.empty();
    std::vector<poly> current = confirming ? unconfirmed.back() : pending.back();
    if (confirming) {
      unconfirmed.pop_back();
    } else {
      pending.pop_back();
    }
    const auto basis = groebner_basis(current);
    if (is_unit_ideal(basis)) {
      continue;
    }
    const auto dim = ideal_dimension(basis);
    if (dim.is_empty) {
      continue;
    }
    if (dim.dimension == N) {
      // The zero ideal: the whole space, irreducible.
      found.push_back({basis, dim});
      continue;
    }

    auto split = cd::project(basis, dim, random, options, counters);
    if (confirming) {
      // A component is confirmed when a fresh projection finds it alone; if
      // it finds more, the first projection merged them, and they go back as
      // candidates themselves.
      if (split.components.size() == 1) {
        found.push_back({basis, dim});
      } else {
        ++counters.resplit;
        for (auto& c : split.components) {
          unconfirmed.push_back(std::move(c));
        }
      }
      continue;
    }
    for (auto& c : split.components) {
      if (options.confirm) {
        unconfirmed.push_back(std::move(c));
      } else {
        found.push_back({c, ideal_dimension(c)});
      }
    }
    if (!split.rest.empty()) {
      std::vector<poly> rest = basis;
      poly product = poly::constant(rational(1));
      for (const auto& h : split.rest) {
        product = product * h;
      }
      rest.push_back(product);
      // The rest may factor where J did not, and the split along factors
      // keeps the ideals small.
      for (const auto& piece : decompose(rest)) {
        pending.push_back(piece.basis);
      }
    }
  }

  // What was found again inside a component already found is dropped; of
  // components with the same variety, the first is kept.
  std::vector<bool> drop(found.size(), false);
  for (std::size_t a = 0; a < found.size(); ++a) {
    for (std::size_t b = 0; b < found.size() && !drop[a]; ++b) {
      if (a == b || drop[b] || found[a].dimension.dimension > found[b].dimension.dimension) {
        continue;
      }
      if (cd::variety_inside(found[a].basis, found[b].basis) &&
          (found[a].dimension.dimension < found[b].dimension.dimension || b < a ||
           !cd::variety_inside(found[b].basis, found[a].basis))) {
        drop[a] = true;
        ++counters.redundant;
      }
    }
  }
  std::vector<variety_component<N, Order>> out;
  for (std::size_t a = 0; a < found.size(); ++a) {
    if (!drop[a]) {
      out.push_back({found[a].basis, found[a].dimension});
    }
  }
  std::stable_sort(out.begin(), out.end(), [](const auto& x, const auto& y) {
    return x.dimension.dimension > y.dimension.dimension;
  });
  return out;
}

}  // namespace varietas

#endif
