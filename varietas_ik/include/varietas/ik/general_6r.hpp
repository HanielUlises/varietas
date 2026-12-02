#ifndef VARIETAS_IK_GENERAL_6R_HPP
#define VARIETAS_IK_GENERAL_6R_HPP

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "varietas/codegen/prime_field.hpp"
#include "varietas/codegen/rational.hpp"
#include "varietas/core/config.hpp"
#include "varietas/core/order/grevlex.hpp"
#include "varietas/core/quotient/quotient_basis.hpp"
#include "varietas/ik/cast_chain.hpp"
#include "varietas/kinematics/chain.hpp"
#include "varietas/kinematics/rationalize.hpp"
#include "varietas/kinematics/rigid_transform.hpp"

// Six revolute joints at a full pose, by the elimination of Raghavan and Roth
// as Manocha and Canny arranged it, for arms whose wrist does not split.
//
// The fixed-pose path solves such an arm exactly, by a Gröbner basis lifted
// from Z/p, and takes seconds a pose. What it computes at every pose is the
// same elimination, and that elimination can be done once, for the arm, with
// the pose left as data. This header does that part.
//
// Cut the loop of the arm, O1 R1 ... O6 R6 Tool = T, at one joint, k, and move
// everything but the three joints before k to the other side:
//
//   O(k-3) R(k-3) O(k-2) R(k-2) O(k-1) R(k-1) Ok  =  rest^-1 R(k)^-1,
//
// where rest holds the other two joints and the pose. The turn R(k) fixes the
// origin of its frame and its axis, so applying both sides to that point p and
// that direction l removes the k-th joint altogether. Of p and l Raghavan and
// Roth form fourteen quantities: p, l, p.p, p.l, p x l and (p.p) l - 2 (p.l) p.
// On the left each is of degree at most one in (cos, sin) of each of the three
// joints, and on the right in those of each of the other two.
//
// Their argument is written in Denavit-Hartenberg frames, and nothing in it
// needs them. A rotation preserves dot and cross products, a translation t
// changes (p.p) l - 2 (p.l) p by terms that the identity
// (t.Qw) Qu - (t.Qu) Qw = t x Q(u x w) brings back to degree one in Q, and so
// the bound holds in whatever frames a robot description uses. That matters
// here because Denavit-Hartenberg frames are not rational in general: the sine
// of the angle between two skew rational axes is a square root.
//
// So each quantity is determined by its values at three angles of each joint,
// 0, pi/2 and pi, whose cosines and sines are exact in any field, and is
// interpolated from them: exactly over Q for the arm's side, and in doubles at
// run time for the pose's side. The right side is linear in the eight
// nonconstant products of (c, s, 1) for its two joints, and the six
// combinations of the fourteen equations that annihilate them leave six
// equations in the three joints on the left. One joint is kept as the unknown,
// x = tan(q/2), and the other two are expanded in half-angle tangents into
// nine monomials. Multiplying the six by one of those two tangents gives
// twelve equations in twelve monomials, Sigma(x) m = 0, with Sigma quadratic in
// x: a 24 x 24 generalised eigenproblem at run time, whose eigenvalues are the
// kept joint and whose eigenvectors carry the other two.
//
// Where it cuts matters. det Sigma(x) vanishes at the kept tangent of every
// configuration, whose monomials are in the kernel there, so any cut for which
// it is not identically zero finds every configuration. But on the arms people
// build many cuts leave it identically zero: the textbook one, at the sixth
// joint keeping the third, does on an arm with three parallel axes and on one
// with a spherical wrist. And a cut that does not can still have roots that are
// no configuration, which a solver must then try and discard: on a general arm
// a cut keeping the second or third joint of its left side has eight beyond
// the factors 1 + x^2, and on a spherical wrist with skewed axes every sound cut
// has eight. There are 36 cuts, the joint removed (three choices, with the
// chain taken either way, which is six), the joint kept (three) and the joint
// the six equations are multiplied by (two).
//
// So the cuts are judged for the arm, exactly, modulo a prime, at two random
// poses. det Sigma(x) is stripped of the factors 1 + x^2 that the
// substitution introduces, and its degree compared with the number of
// configurations, which is read off the arm's own Gröbner basis. A cut is
// complete when the degree is at least that number and the same at both poses,
// and exact when it is equal; the exact ones come first.
namespace varietas {
namespace ik {
namespace six_r {

constexpr std::size_t quantity_count = 14;
constexpr std::size_t side_monomials = 9;   // (c, s, 1) x (c, s, 1)
constexpr std::size_t lhs_size = quantity_count * 27;
constexpr std::size_t rhs_size = quantity_count * side_monomials;
constexpr std::size_t sigma_size = 12;

// The cosine and sine of one joint's angle.
template <class Coeff>
struct turn {
  Coeff c;
  Coeff s;
};

// The cosine and sine of the angle whose half-angle tangent is t.
template <class Coeff>
turn<Coeff> turn_of_tangent(const Coeff& t) {
  using traits = coefficient_traits<Coeff>;
  const Coeff one = traits::one();
  const Coeff d = traits::inverse(one + t * t);
  return {(one - t * t) * d, (t + t) * d};
}

// The angles the quantities are sampled at, 0, pi/2 and pi, in that order.
template <class Coeff>
std::array<turn<Coeff>, 3> grid() {
  using traits = coefficient_traits<Coeff>;
  const Coeff zero = traits::zero();
  const Coeff one = traits::one();
  return {turn<Coeff>{one, zero}, turn<Coeff>{zero, one}, turn<Coeff>{traits::negate(one), zero}};
}

// The arm as a loop of six placements and turns, possibly taken from the tool
// to the base. Reversed, T^-1 = Tool^-1 R6^-1 O6^-1 ... R1^-1 O1^-1, which is a
// chain of the same kind: placements Tool^-1, O6^-1, ..., O2^-1, axes -a6, ...,
// -a1, each joint at its own angle, and tool O1^-1. Joint i of the reversed
// loop is joint 5 - i of the arm.
template <class Coeff>
struct loop {
  std::array<rigid_transform<Coeff>, 6> origin;
  std::array<vector3<Coeff>, 6> axis;
  // A prismatic joint slides along its axis by a displacement d, and enters
  // the fourteen quantities with degree at most two, on the basis (d, d^2, 1)
  // where a revolute joint has (cos, sin, 1).
  std::array<bool, 6> prismatic{};
  rigid_transform<Coeff> tool;
};

// From a chain of exactly six moving joints, folded.
template <class Coeff>
loop<Coeff> loop_of(const chain<Coeff>& folded, bool reversed) {
  using traits = coefficient_traits<Coeff>;
  VARIETAS_ASSERT(folded.joints().size() == 6);
  loop<Coeff> out;
  const auto& j = folded.joints();
  for (std::size_t i = 0; i < 6; ++i) {
    out.prismatic[i] = j[reversed ? 5 - i : i].type == joint_type::prismatic;
  }
  if (!reversed) {
    for (std::size_t i = 0; i < 6; ++i) {
      out.origin[i] = j[i].origin;
      out.axis[i] = j[i].axis;
    }
    out.tool = folded.tool();
    return out;
  }
  const Coeff minus_one = traits::negate(traits::one());
  out.origin[0] = folded.tool().inverse();
  for (std::size_t i = 1; i < 6; ++i) {
    out.origin[i] = j[6 - i].origin.inverse();
  }
  for (std::size_t i = 0; i < 6; ++i) {
    out.axis[i] = minus_one * j[5 - i].axis;
  }
  out.tool = j[0].origin.inverse();
  return out;
}

// The pose the loop closes on: T, or T^-1 for the reversed loop.
template <class Coeff>
rigid_transform<Coeff> loop_pose(const rigid_transform<Coeff>& target, bool reversed) {
  return reversed ? target.inverse() : target;
}

// Where the loop is cut.
struct arrangement {
  bool reversed = false;
  // The joint removed, of the loop, 3, 4 or 5. The three before it are the
  // left side, the other two the right.
  std::size_t stripped = 5;
  // Which of the three on the left is the eigenvalue, 0, 1 or 2 in loop order.
  // The textbook cut removes the sixth joint and keeps the third.
  std::size_t eigen = 0;
  // Of the other two, which multiplies the six equations: the first in loop
  // order, or with swapped set, the second.
  bool swapped = false;

  // The left side's joints, of the loop, in the order kept, multiplied, other.
  std::array<std::size_t, 3> lhs_joints() const {
    const std::size_t first = stripped - 3;
    std::array<std::size_t, 2> others{};
    std::size_t n = 0;
    for (std::size_t k = 0; k < 3; ++k) {
      if (k != eigen) {
        others[n++] = k;
      }
    }
    if (swapped) {
      std::swap(others[0], others[1]);
    }
    return {first + eigen, first + others[0], first + others[1]};
  }

  // The right side's joints, of the loop, ascending.
  std::array<std::size_t, 2> rhs_joints() const {
    std::array<std::size_t, 2> out{};
    std::size_t n = 0;
    for (std::size_t i = 0; i < 6; ++i) {
      if (i != stripped && (i + 3 < stripped || i >= stripped)) {
        out[n++] = i;
      }
    }
    return out;
  }

  // The arm's joint that loop joint i is.
  std::size_t arm_joint(std::size_t i) const { return reversed ? 5 - i : i; }

  friend bool operator==(const arrangement& a, const arrangement& b) {
    return a.reversed == b.reversed && a.stripped == b.stripped && a.eigen == b.eigen &&
           a.swapped == b.swapped;
  }
};

// Every cut, the textbook one first.
inline std::vector<arrangement> all_arrangements() {
  std::vector<arrangement> out;
  out.push_back(arrangement{});
  for (const bool reversed : {false, true}) {
    for (std::size_t stripped = 5; stripped >= 3; --stripped) {
      for (std::size_t eigen = 3; eigen-- > 0;) {
        for (const bool swapped : {false, true}) {
          const arrangement a{reversed, stripped, eigen, swapped};
          if (!(a == out.front())) {
            out.push_back(a);
          }
        }
      }
    }
  }
  return out;
}

// The placement and motion of loop joint i: turned to (c, s), or for a
// prismatic joint slid by d = t.c.
template <class Coeff>
rigid_transform<Coeff> turned(const loop<Coeff>& l, std::size_t i, const turn<Coeff>& t) {
  if (l.prismatic[i]) {
    return l.origin[i] * rigid_transform<Coeff>::translation_only(t.c * l.axis[i]);
  }
  return l.origin[i] * rigid_transform<Coeff>::rotation_only(rotation_about_axis(l.axis[i], t.c, t.s));
}

// The fourteen quantities of a point and a direction.
template <class Coeff>
std::array<Coeff, quantity_count> quantities(const vector3<Coeff>& p, const vector3<Coeff>& l) {
  const Coeff two = coefficient_traits<Coeff>::one() + coefficient_traits<Coeff>::one();
  const Coeff pp = p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
  const Coeff pl = p[0] * l[0] + p[1] * l[1] + p[2] * l[2];
  std::array<Coeff, quantity_count> q;
  for (std::size_t i = 0; i < 3; ++i) {
    q[i] = p[i];
    q[3 + i] = l[i];
    q[11 + i] = pp * l[i] - two * pl * p[i];
  }
  q[6] = pp;
  q[7] = pl;
  q[8] = p[1] * l[2] - p[2] * l[1];
  q[9] = p[2] * l[0] - p[0] * l[2];
  q[10] = p[0] * l[1] - p[1] * l[0];
  return q;
}

// The left side at the three joints before the cut, given in loop order.
template <class Coeff>
std::array<Coeff, quantity_count> lhs_values(const loop<Coeff>& l, std::size_t stripped,
                                             const std::array<turn<Coeff>, 3>& turns) {
  const std::size_t first = stripped - 3;
  const rigid_transform<Coeff> m = turned(l, first, turns[0]) * turned(l, first + 1, turns[1]) *
                                   turned(l, first + 2, turns[2]) * l.origin[stripped];
  return quantities(m.translation(), m.rotation() * l.axis[stripped]);
}

// The right side at the other two joints for the loop's pose, their turns
// given in the order the loop meets them after the cut: those after it, then
// those at the start of the loop.
template <class Coeff>
std::array<Coeff, quantity_count> rhs_values(const loop<Coeff>& l, std::size_t stripped,
                                             const rigid_transform<Coeff>& pose,
                                             const std::array<turn<Coeff>, 2>& turns) {
  // rest = O(k+1) R(k+1) ... O6 R6 (Tool T^-1) O1 R1 ... O(k-3) R(k-3).
  rigid_transform<Coeff> rest = rigid_transform<Coeff>::identity();
  std::size_t used = 0;
  for (std::size_t i = stripped + 1; i < 6; ++i) {
    rest = rest * turned(l, i, turns[used++]);
  }
  rest = rest * l.tool * pose.inverse();
  for (std::size_t i = 0; i + 3 < stripped; ++i) {
    rest = rest * turned(l, i, turns[used++]);
  }
  VARIETAS_ASSERT(used == 2);
  const rigid_transform<Coeff> g = rest.inverse();
  return quantities(g.translation(), g.rotation() * l.axis[stripped]);
}

// The coefficients on (c, s, 1) from values at 0, pi/2 and pi; for a prismatic
// joint, on (d, d^2, 1) from values at d = 1, 0 and -1, which the same grid
// gives, its cosines being 1, 0 and -1.
template <class Coeff>
std::array<Coeff, 3> interpolate(const Coeff& f0, const Coeff& f1, const Coeff& f2,
                                 bool prismatic = false) {
  using traits = coefficient_traits<Coeff>;
  const Coeff half = traits::inverse(traits::one() + traits::one());
  const Coeff k = half * (f0 + f2);
  if (prismatic) {
    return {half * (f0 - f2), k - f1, f1};
  }
  return {half * (f0 - f2), f1 - k, k};
}

// The basis a joint's value is expanded on: (c, s, 1), or (d, d^2, 1).
template <class Coeff>
std::array<Coeff, 3> basis_of(const turn<Coeff>& t, bool prismatic) {
  const Coeff one = coefficient_traits<Coeff>::one();
  return prismatic ? std::array<Coeff, 3>{t.c, t.c * t.c, one} : std::array<Coeff, 3>{t.c, t.s, one};
}

// The left side as a tensor, lhs[((m * 3 + t) * 3 + a) * 3 + b], with t, a and
// b the (c, s, 1) coefficients of the kept, multiplied and other joint. It
// depends on the arm only.
template <class Coeff>
std::vector<Coeff> lhs_tensor(const loop<Coeff>& l, const arrangement& arr) {
  const auto g = grid<Coeff>();
  // values[((i * 3 + j) * 3 + k) * 14 + m] for loop-order joints at grid i, j, k
  std::vector<Coeff> values(27 * quantity_count);
  for (std::size_t i = 0; i < 3; ++i) {
    for (std::size_t j = 0; j < 3; ++j) {
      for (std::size_t k = 0; k < 3; ++k) {
        const auto q = lhs_values(l, arr.stripped, {g[i], g[j], g[k]});
        for (std::size_t m = 0; m < quantity_count; ++m) {
          values[((i * 3 + j) * 3 + k) * quantity_count + m] = q[m];
        }
      }
    }
  }
  // Interpolate along each joint in turn, in place.
  for (std::size_t axis = 0; axis < 3; ++axis) {
    const std::size_t stride = (axis == 0 ? 9 : axis == 1 ? 3 : 1) * quantity_count;
    for (std::size_t base = 0; base < values.size(); ++base) {
      const std::size_t digit = (base / stride) % 3;
      if (digit != 0) {
        continue;
      }
      const bool prismatic = l.prismatic[arr.stripped - 3 + axis];
      const auto c = interpolate(values[base], values[base + stride], values[base + 2 * stride],
                                 prismatic);
      for (std::size_t d = 0; d < 3; ++d) {
        values[base + d * stride] = c[d];
      }
    }
  }
  // Reorder the joints from loop order to kept, multiplied, other.
  const std::size_t first = arr.stripped - 3;
  const auto order = arr.lhs_joints();
  std::vector<Coeff> out(lhs_size);
  std::array<std::size_t, 3> index{};
  for (std::size_t m = 0; m < quantity_count; ++m) {
    for (std::size_t t = 0; t < 3; ++t) {
      for (std::size_t a = 0; a < 3; ++a) {
        for (std::size_t b = 0; b < 3; ++b) {
          index[order[0] - first] = t;
          index[order[1] - first] = a;
          index[order[2] - first] = b;
          out[((m * 3 + t) * 3 + a) * 3 + b] =
              values[((index[0] * 3 + index[1]) * 3 + index[2]) * quantity_count + m];
        }
      }
    }
  }
  return out;
}

// The right side as a tensor, rhs[m * 9 + a * 3 + b], with a and b the
// (c, s, 1) coefficients of the right side's two joints, ascending; index 8 is
// the constant. It depends on the pose, of the loop.
template <class Coeff>
std::vector<Coeff> rhs_tensor(const loop<Coeff>& l, const arrangement& arr,
                              const rigid_transform<Coeff>& pose) {
  const auto g = grid<Coeff>();
  // The right side's turns are taken by rhs_values in loop order after the
  // cut: the joints after it first, then those at the start of the loop. For
  // a cut at the last joint that is ascending; otherwise the joint after the
  // cut comes first, and is the larger.
  const auto joints = arr.rhs_joints();
  const bool wraps = joints[1] > arr.stripped && joints[0] < arr.stripped;
  std::vector<Coeff> values(9 * quantity_count);
  for (std::size_t i = 0; i < 3; ++i) {
    for (std::size_t j = 0; j < 3; ++j) {
      const auto q = wraps ? rhs_values(l, arr.stripped, pose, {g[j], g[i]})
                           : rhs_values(l, arr.stripped, pose, {g[i], g[j]});
      for (std::size_t m = 0; m < quantity_count; ++m) {
        values[(i * 3 + j) * quantity_count + m] = q[m];
      }
    }
  }
  std::vector<Coeff> out(rhs_size);
  for (std::size_t m = 0; m < quantity_count; ++m) {
    std::array<Coeff, 9> c;
    for (std::size_t j = 0; j < 3; ++j) {
      const auto col = interpolate(values[(0 * 3 + j) * quantity_count + m],
                                   values[(1 * 3 + j) * quantity_count + m],
                                   values[(2 * 3 + j) * quantity_count + m],
                                   l.prismatic[joints[0]]);
      for (std::size_t a = 0; a < 3; ++a) {
        c[a * 3 + j] = col[a];
      }
    }
    for (std::size_t a = 0; a < 3; ++a) {
      const auto row = interpolate(c[a * 3], c[a * 3 + 1], c[a * 3 + 2], l.prismatic[joints[1]]);
      for (std::size_t b = 0; b < 3; ++b) {
        out[m * 9 + a * 3 + b] = row[b];
      }
    }
  }
  return out;
}

// The left tensor evaluated at three turns, kept, multiplied, other.
template <class Coeff>
std::array<Coeff, quantity_count> evaluate_lhs(const std::vector<Coeff>& lhs,
                                               const std::array<turn<Coeff>, 3>& t,
                                               const std::array<bool, 3>& prismatic = {}) {
  std::array<std::array<Coeff, 3>, 3> u;
  for (std::size_t k = 0; k < 3; ++k) {
    u[k] = basis_of(t[k], prismatic[k]);
  }
  std::array<Coeff, quantity_count> out;
  for (std::size_t m = 0; m < quantity_count; ++m) {
    Coeff v = coefficient_traits<Coeff>::zero();
    for (std::size_t a = 0; a < 3; ++a) {
      for (std::size_t b = 0; b < 3; ++b) {
        for (std::size_t c = 0; c < 3; ++c) {
          v = v + lhs[((m * 3 + a) * 3 + b) * 3 + c] * u[0][a] * u[1][b] * u[2][c];
        }
      }
    }
    out[m] = v;
  }
  return out;
}

// The right tensor evaluated at two turns, ascending.
template <class Coeff>
std::array<Coeff, quantity_count> evaluate_rhs(const std::vector<Coeff>& rhs,
                                               const std::array<turn<Coeff>, 2>& t,
                                               const std::array<bool, 2>& prismatic = {}) {
  const std::array<Coeff, 3> u0 = basis_of(t[0], prismatic[0]);
  const std::array<Coeff, 3> u1 = basis_of(t[1], prismatic[1]);
  std::array<Coeff, quantity_count> out;
  for (std::size_t m = 0; m < quantity_count; ++m) {
    Coeff v = coefficient_traits<Coeff>::zero();
    for (std::size_t a = 0; a < 3; ++a) {
      for (std::size_t b = 0; b < 3; ++b) {
        v = v + rhs[m * 9 + a * 3 + b] * u0[a] * u1[b];
      }
    }
    out[m] = v;
  }
  return out;
}

// A basis of the left null space of the 14 x 8 matrix of the right side's
// nonconstant columns, over an exact field, as rows of 14. Six rows when the
// eight columns are independent, more when they are not.
template <class Coeff>
std::vector<std::array<Coeff, quantity_count>> left_null_space(const std::vector<Coeff>& rhs) {
  using traits = coefficient_traits<Coeff>;
  static_assert(traits::is_exact, "the exact null space needs an exact field");
  // Row-reduce the transpose, 8 x 14.
  std::array<std::array<Coeff, quantity_count>, 8> a;
  for (std::size_t r = 0; r < 8; ++r) {
    for (std::size_t c = 0; c < quantity_count; ++c) {
      a[r][c] = rhs[c * 9 + r];
    }
  }
  std::vector<std::size_t> pivots;
  std::size_t row = 0;
  for (std::size_t col = 0; col < quantity_count && row < 8; ++col) {
    std::size_t p = row;
    while (p < 8 && traits::is_zero(a[p][col])) {
      ++p;
    }
    if (p == 8) {
      continue;
    }
    std::swap(a[p], a[row]);
    const Coeff inv = traits::inverse(a[row][col]);
    for (std::size_t c = 0; c < quantity_count; ++c) {
      a[row][c] = a[row][c] * inv;
    }
    for (std::size_t r = 0; r < 8; ++r) {
      if (r != row && !traits::is_zero(a[r][col])) {
        const Coeff f = a[r][col];
        for (std::size_t c = 0; c < quantity_count; ++c) {
          a[r][c] = a[r][c] - f * a[row][c];
        }
      }
    }
    pivots.push_back(col);
    ++row;
  }
  std::vector<std::array<Coeff, quantity_count>> out;
  for (std::size_t free = 0; free < quantity_count; ++free) {
    bool is_pivot = false;
    for (const std::size_t p : pivots) {
      is_pivot = is_pivot || p == free;
    }
    if (is_pivot) {
      continue;
    }
    std::array<Coeff, quantity_count> w;
    w.fill(traits::zero());
    w[free] = traits::one();
    for (std::size_t r = 0; r < pivots.size(); ++r) {
      w[pivots[r]] = traits::negate(a[r][free]);
    }
    out.push_back(w);
  }
  return out;
}

// Sigma(x) = sigma[0] + sigma[1] x + sigma[2] x^2, each 12 x 12 row-major,
// from the two tensors and six rows annihilating the right side's
// nonconstant columns. Column (i, j), at i * 3 + j, is the monomial
// x_a^i x_b^j of the multiplied and the other joint's tangents, i < 4, j < 3;
// rows 6 to 11 are rows 0 to 5 multiplied by x_a.
template <class Coeff>
std::array<std::vector<Coeff>, 3> sigma(const std::vector<Coeff>& lhs, const std::vector<Coeff>& rhs,
                                        const std::vector<std::array<Coeff, quantity_count>>& w,
                                        const std::array<bool, 3>& prismatic = {}) {
  using traits = coefficient_traits<Coeff>;
  VARIETAS_ASSERT(w.size() == 6);
  const Coeff zero = traits::zero();
  const Coeff one = traits::one();
  const Coeff two = one + one;
  const Coeff minus_one = traits::negate(one);
  // c = 1 - x^2, s = 2x, 1 = 1 + x^2, all over 1 + x^2; and for a prismatic
  // joint, whose variable is d itself, d = x, d^2 = x^2, 1 = 1.
  const Coeff revolute_powers[3][3] = {{one, zero, minus_one}, {zero, two, zero}, {one, zero, one}};
  const Coeff prismatic_powers[3][3] = {{zero, one, zero}, {zero, zero, one}, {one, zero, zero}};
  const auto powers = [&](std::size_t joint, std::size_t basis, std::size_t power) -> const Coeff& {
    return prismatic[joint] ? prismatic_powers[basis][power] : revolute_powers[basis][power];
  };

  std::array<std::vector<Coeff>, 3> out;
  for (auto& m : out) {
    m.assign(sigma_size * sigma_size, zero);
  }
  for (std::size_t e = 0; e < 6; ++e) {
    // E[t][a][b] = sum_m w[m] (lhs - constant of rhs at t = a = b = const).
    Coeff E[3][3][3];
    for (std::size_t t = 0; t < 3; ++t) {
      for (std::size_t a = 0; a < 3; ++a) {
        for (std::size_t b = 0; b < 3; ++b) {
          Coeff v = zero;
          for (std::size_t m = 0; m < quantity_count; ++m) {
            Coeff entry = lhs[((m * 3 + t) * 3 + a) * 3 + b];
            if (t == 2 && a == 2 && b == 2) {
              entry = entry - rhs[m * 9 + 8];
            }
            v = v + w[e][m] * entry;
          }
          E[t][a][b] = v;
        }
      }
    }
    for (std::size_t k = 0; k < 3; ++k) {
      for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
          Coeff v = zero;
          for (std::size_t t = 0; t < 3; ++t) {
            for (std::size_t a = 0; a < 3; ++a) {
              for (std::size_t b = 0; b < 3; ++b) {
                v = v + E[t][a][b] * powers(0, t, k) * powers(1, a, i) * powers(2, b, j);
              }
            }
          }
          for (std::size_t shift = 0; shift < 2; ++shift) {
            const std::size_t r = e + 6 * shift;
            const std::size_t c = (i + shift) * 3 + j;
            out[k][r * sigma_size + c] = out[k][r * sigma_size + c] + v;
          }
        }
      }
    }
  }
  return out;
}

// det of a square matrix over an exact field.
template <class Coeff>
Coeff determinant(std::vector<Coeff> m, std::size_t n) {
  using traits = coefficient_traits<Coeff>;
  Coeff det = traits::one();
  for (std::size_t col = 0; col < n; ++col) {
    std::size_t p = col;
    while (p < n && traits::is_zero(m[p * n + col])) {
      ++p;
    }
    if (p == n) {
      return traits::zero();
    }
    if (p != col) {
      for (std::size_t c = 0; c < n; ++c) {
        std::swap(m[p * n + c], m[col * n + c]);
      }
      det = traits::negate(det);
    }
    det = det * m[col * n + col];
    const Coeff inv = traits::inverse(m[col * n + col]);
    for (std::size_t r = col + 1; r < n; ++r) {
      if (traits::is_zero(m[r * n + col])) {
        continue;
      }
      const Coeff f = m[r * n + col] * inv;
      for (std::size_t c = col; c < n; ++c) {
        m[r * n + c] = m[r * n + c] - f * m[col * n + c];
      }
    }
  }
  return det;
}

// det Sigma(x) as its coefficients, constant first, of degree at most 24, by
// evaluation at 0, ..., 24 and Newton interpolation. Exact fields only; the
// trailing zero coefficients are dropped, so an empty result is the zero
// polynomial.
template <class Coeff>
std::vector<Coeff> determinant_polynomial(const std::array<std::vector<Coeff>, 3>& s) {
  using traits = coefficient_traits<Coeff>;
  constexpr std::size_t points = 2 * sigma_size + 1;
  std::vector<Coeff> xs(points);
  std::vector<Coeff> ys(points);
  Coeff x = traits::zero();
  for (std::size_t k = 0; k < points; ++k) {
    std::vector<Coeff> m(sigma_size * sigma_size);
    for (std::size_t i = 0; i < m.size(); ++i) {
      m[i] = s[0][i] + x * (s[1][i] + x * s[2][i]);
    }
    xs[k] = x;
    ys[k] = determinant(std::move(m), sigma_size);
    x = x + traits::one();
  }
  // Divided differences, then expand the Newton form.
  for (std::size_t j = 1; j < points; ++j) {
    for (std::size_t k = points - 1; k >= j; --k) {
      ys[k] = (ys[k] - ys[k - 1]) * traits::inverse(xs[k] - xs[k - j]);
    }
  }
  std::vector<Coeff> poly{ys[points - 1]};
  for (std::size_t k = points - 1; k-- > 0;) {
    // poly = poly * (x - xs[k]) + ys[k]
    std::vector<Coeff> next(poly.size() + 1, traits::zero());
    for (std::size_t i = 0; i < poly.size(); ++i) {
      next[i + 1] = next[i + 1] + poly[i];
      next[i] = next[i] - xs[k] * poly[i];
    }
    next[0] = next[0] + ys[k];
    poly = std::move(next);
  }
  while (!poly.empty() && traits::is_zero(poly.back())) {
    poly.pop_back();
  }
  return poly;
}

// The polynomial with every factor 1 + x^2 divided out, and how many there were.
template <class Coeff>
std::vector<Coeff> strip_half_angle_factors(std::vector<Coeff> p, std::size_t* removed = nullptr) {
  using traits = coefficient_traits<Coeff>;
  std::size_t count = 0;
  while (p.size() >= 3) {
    // Divide by x^2 + 1, from the top.
    std::vector<Coeff> q(p.size() - 2, traits::zero());
    std::vector<Coeff> r = p;
    for (std::size_t k = p.size() - 1; k >= 2; --k) {
      const Coeff c = r[k];
      q[k - 2] = c;
      r[k] = traits::zero();
      r[k - 2] = r[k - 2] - c;
    }
    if (!traits::is_zero(r[0]) || !traits::is_zero(r[1])) {
      break;
    }
    p = std::move(q);
    ++count;
  }
  if (removed != nullptr) {
    *removed = count;
  }
  return p;
}

// The pose of the arm at the given half-angle tangents, or for a prismatic
// joint, displacements.
template <class Coeff>
rigid_transform<Coeff> forward(const chain<Coeff>& folded, const std::array<Coeff, 6>& tangents) {
  rigid_transform<Coeff> m = rigid_transform<Coeff>::identity();
  for (std::size_t i = 0; i < 6; ++i) {
    const auto& j = folded.joints()[i];
    if (j.type == joint_type::prismatic) {
      m = m * j.origin * rigid_transform<Coeff>::translation_only(tangents[i] * j.axis);
      continue;
    }
    const auto t = turn_of_tangent(tangents[i]);
    m = m * j.origin * rigid_transform<Coeff>::rotation_only(rotation_about_axis(j.axis, t.c, t.s));
  }
  return m * folded.tool();
}

// The number of roots of det Sigma(x) other than the substitution's, for a cut
// of the loop at a pose of the loop; degenerate when Sigma is singular for
// every x or the right side's columns are dependent.
constexpr std::size_t degenerate = static_cast<std::size_t>(-1);

template <class Coeff>
std::size_t root_count(const loop<Coeff>& l, const arrangement& arr,
                       const rigid_transform<Coeff>& pose) {
  const auto lhs = lhs_tensor(l, arr);
  const auto rhs = rhs_tensor(l, arr, pose);
  const auto w = left_null_space(rhs);
  if (w.size() != 6) {
    return degenerate;
  }
  const auto kept = arr.lhs_joints();
  const std::array<bool, 3> prismatic{l.prismatic[kept[0]], l.prismatic[kept[1]],
                                      l.prismatic[kept[2]]};
  const auto det = determinant_polynomial(sigma(lhs, rhs, w, prismatic));
  if (det.empty()) {
    return degenerate;
  }
  // The factors 1 + x^2 are the half-angle substitution's, and only a
  // revolute kept joint has them.
  return prismatic[0] ? det.size() - 1 : strip_half_angle_factors(det).size() - 1;
}

}  // namespace six_r

enum class general_6r_status {
  ok,
  // Not six moving joints, or none of them revolute.
  wrong_joints,
  // The configurations at a general pose are not finite in number: two joints
  // that only ever move together, say.
  not_finitely_many,
  // det Sigma is identically zero, or has fewer roots than the arm has
  // configurations, for every cut of the loop.
  every_arrangement_degenerate,
};

inline const char* to_string(general_6r_status status) {
  switch (status) {
    case general_6r_status::ok:
      return "ok";
    case general_6r_status::wrong_joints:
      return "the elimination is for six moving joints, at least one revolute";
    case general_6r_status::not_finitely_many:
      return "the arm reaches a general pose in infinitely many configurations";
    case general_6r_status::every_arrangement_degenerate:
      return "every cut of the loop leaves a determinant that misses configurations";
  }
  return "unknown";
}

// An arm, the cuts of its loop that are sound, and the arm's side of each,
// exactly. What the runtime and the emitter consume.
struct general_6r_formulation {
  general_6r_status status = general_6r_status::ok;

  // The configurations at a general pose, from the arm's Gröbner basis modulo
  // a prime: an upper bound on the real ones, 16 for a general arm.
  std::size_t configurations = 0;

  // The folded chain, the complete cuts, fewest roots first, and for each the
  // number of roots of det Sigma beyond the factors 1 + x^2, and its left
  // tensor over Q. A cut with as many roots as configurations is exact; the
  // roots of any other include some that are no configuration.
  chain<rational> arm;
  std::vector<six_r::arrangement> admissible;
  std::vector<std::size_t> roots;
  std::vector<std::vector<rational>> lhs;

  bool exact(std::size_t k) const { return roots[k] == configurations; }

  bool ok() const noexcept { return status == general_6r_status::ok; }
};

struct general_6r_options {
  // The prime the count and the cuts are decided modulo, and the seed of the
  // poses they are decided at. Two poses are tried, and a cut must pass both.
  std::uint32_t prime = 2147483629u;
  std::uint64_t seed = 0x9e3779b97f4a7c15ull;
};

namespace six_r {
namespace detail {

// A deterministic generator, so that a formulation is the same on every run.
inline std::uint64_t next(std::uint64_t& state) {
  state = state * 6364136223846793005ull + 1442695040888963407ull;
  return state >> 33;
}

inline residue random_tangent(std::uint64_t& state) {
  for (;;) {
    const residue t = residue(static_cast<long long>(next(state) % 1000003)) /
                      residue(static_cast<long long>(1 + next(state) % 999983));
    if (!coefficient_traits<residue>::is_zero(coefficient_traits<residue>::one() + t * t)) {
      return t;
    }
  }
}

}  // namespace detail
}  // namespace six_r

// Decides, for a six-joint arm, how many configurations it has at a general
// pose and which cuts of its loop find them all, and computes the arm's side
// of each such cut over Q.
//
// The count is the dimension of the quotient by the arm's saturated pose ideal
// at a random pose modulo a prime, one F4 image: seconds on six joints, which
// is paid once, here. It is right unless the prime or the pose is special, and
// the probability of that is of the order of the degree over the prime.
inline general_6r_formulation formulate_general_6r(const chain<rational>& robot,
                                                   const general_6r_options& options = {}) {
  general_6r_formulation result;
  const chain<rational> folded = robot.fold_fixed_joints();
  result.arm = folded;
  if (folded.joints().size() != 6 || folded.degrees_of_freedom() != 6) {
    result.status = general_6r_status::wrong_joints;
    return result;
  }
  std::size_t revolute = 0;
  for (const auto& j : folded.joints()) {
    revolute += j.type == joint_type::revolute ? 1 : 0;
  }
  if (revolute == 0) {
    // Every cut removes a revolute joint, by its fixed axis.
    result.status = general_6r_status::wrong_joints;
    return result;
  }

  residue::select(options.prime);
  const chain<residue> image = cast_chain<residue>(folded);
  std::uint64_t state = options.seed;
  std::array<rigid_transform<residue>, 2> poses;
  for (auto& pose : poses) {
    std::array<residue, 6> t;
    for (auto& v : t) {
      v = six_r::detail::random_tangent(state);
    }
    pose = six_r::forward(image, t);
  }

  const auto basis = kinematic_ideal_generators<6, grevlex>(
      image, split_pose_residuals<6, grevlex>(image, poses[0]));
  const quotient_basis<6> quotient = standard_monomials(basis);
  if (!quotient.is_zero_dimensional) {
    result.status = general_6r_status::not_finitely_many;
    return result;
  }
  result.configurations = quotient.dimension();

  struct candidate {
    six_r::arrangement arr;
    std::size_t roots;
  };
  std::vector<candidate> complete;
  for (const auto& arr : six_r::all_arrangements()) {
    const auto l = six_r::loop_of(image, arr.reversed);
    if (l.prismatic[arr.stripped]) {
      continue;  // the joint removed must fix a point on its axis
    }
    const std::size_t first = six_r::root_count(l, arr, six_r::loop_pose(poses[0], arr.reversed));
    if (first == six_r::degenerate || first < result.configurations) {
      continue;
    }
    if (six_r::root_count(l, arr, six_r::loop_pose(poses[1], arr.reversed)) == first) {
      complete.push_back({arr, first});
    }
  }
  std::stable_sort(complete.begin(), complete.end(),
                   [](const candidate& a, const candidate& b) { return a.roots < b.roots; });
  for (const auto& c : complete) {
    result.admissible.push_back(c.arr);
    result.roots.push_back(c.roots);
    result.lhs.push_back(six_r::lhs_tensor(six_r::loop_of(folded, c.arr.reversed), c.arr));
  }
  if (result.admissible.empty()) {
    result.status = general_6r_status::every_arrangement_degenerate;
  }
  return result;
}

}  // namespace ik
}  // namespace varietas

#endif
