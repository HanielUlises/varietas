// The irreducible components over Q, on varieties whose components are known.
//
// Three kinds of claim. Where the split along factors already finds the
// components, the components agree with it. Where it cannot, because no basis
// element factors, they are the ones put in: three skew lines on a cubic
// surface, two pairs of points each defined over Q, two pairs of complex
// points cut out by a quartic that is irreducible as written. And they are
// exact and irreducible, checked without trusting the algorithm: their union
// is V(I) by the radical test test_decompose uses, and a zero-dimensional
// component's points are one orbit over Q, since the minimal polynomial of a
// linear form in general position on it is irreducible.

#include <algorithm>
#include <cstddef>
#include <vector>

#include <gtest/gtest.h>

#include "varietas/codegen/components.hpp"
#include "varietas/codegen/factor.hpp"
#include "varietas/codegen/rational.hpp"
#include "varietas/core/ideal/buchberger.hpp"
#include "varietas/core/ideal/saturation.hpp"
#include "varietas/core/order/grevlex.hpp"
#include "varietas/core/order/lex.hpp"
#include "varietas/core/polynomial.hpp"
#include "varietas/core/quotient/quotient_basis.hpp"

namespace {

using varietas::grevlex;
using varietas::make_rational;
using varietas::rational;

using poly = varietas::polynomial<rational, 3, grevlex>;

poly x() { return poly::variable(0); }
poly y() { return poly::variable(1); }
poly z() { return poly::variable(2); }
poly c(std::int64_t n, std::int64_t d = 1) { return poly::constant(make_rational(n, d)); }

std::vector<poly> product(const std::vector<poly>& a, const std::vector<poly>& b) {
  std::vector<poly> out;
  for (const auto& p : a) {
    for (const auto& q : b) {
      out.push_back(p * q);
    }
  }
  return out;
}

bool in_radical(const poly& f, const std::vector<poly>& generators) {
  return varietas::is_unit_ideal(varietas::saturate(generators, f));
}

// Every component lies in V(I), and V(I) lies in their union.
template <class Components>
void expect_exact_union(const std::vector<poly>& generators, const Components& components) {
  const auto basis = varietas::groebner_basis(generators);
  for (const auto& component : components) {
    for (const poly& g : basis) {
      EXPECT_TRUE(varietas::is_member(g, component.basis) || in_radical(g, component.basis));
    }
  }
  std::vector<std::size_t> index(components.size(), 0);
  while (true) {
    poly p = c(1);
    for (std::size_t k = 0; k < components.size(); ++k) {
      p = p * components[k].basis[index[k]];
    }
    EXPECT_TRUE(in_radical(p, generators));
    std::size_t k = 0;
    while (k < components.size() && ++index[k] == components[k].basis.size()) {
      index[k] = 0;
      ++k;
    }
    if (k == components.size()) {
      break;
    }
  }
}

// The same variety: each ideal's generators vanish on the other's variety.
bool same_variety(const std::vector<poly>& a, const std::vector<poly>& b) {
  const auto inside = [](const std::vector<poly>& inner, const std::vector<poly>& outer) {
    return std::all_of(outer.begin(), outer.end(), [&](const poly& g) {
      return varietas::is_member(g, inner) || in_radical(g, inner);
    });
  };
  return inside(a, b) && inside(b, a);
}

template <class Components>
bool has_component(const Components& components, const std::vector<poly>& generators) {
  return std::any_of(components.begin(), components.end(),
                     [&](const auto& k) { return same_variety(k.basis, generators); });
}

// The points of a zero-dimensional variety are one orbit under Galois when
// the minimal polynomial of a linear form taking different values at them is
// irreducible over Q. The form 3x - 5y + 7z is checked to take different
// values: its minimal polynomial has as many roots as the variety has points.
bool one_orbit(const std::vector<poly>& basis) {
  // In four variables with t last, under lex, which eliminates x, y and z.
  using lpoly = varietas::polynomial<rational, 4, varietas::lex>;
  std::vector<lpoly> lifted;
  for (const auto& g : basis) {
    std::vector<lpoly::term> terms;
    for (const auto& t : g.terms()) {
      terms.push_back({varietas::monomial<4>({t.mon[0], t.mon[1], t.mon[2], 0}), t.coeff});
    }
    lifted.push_back(lpoly(std::move(terms)));
  }
  const auto k = [](std::int64_t n) { return lpoly::constant(rational(n)); };
  lifted.push_back(lpoly::variable(3) - k(3) * lpoly::variable(0) + k(5) * lpoly::variable(1) -
                   k(7) * lpoly::variable(2));
  for (const auto& g : varietas::groebner_basis(lifted)) {
    bool only_t = true;
    for (const auto& t : g.terms()) {
      only_t = only_t && t.mon[0] == 0 && t.mon[1] == 0 && t.mon[2] == 0;
    }
    if (only_t && g.degree() > 0) {
      // As many roots as points, so the form separates them; then one
      // irreducible factor is one orbit.
      if (static_cast<std::size_t>(g.degree()) != varietas::standard_monomials(basis).dimension()) {
        return false;
      }
      const auto f = varietas::factor(g);
      return f.factors.size() == 1 && f.factors.front().multiplicity == 1;
    }
  }
  return false;
}

TEST(Components, AgreeWithTheSplitAlongFactorsWhereThatIsComplete) {
  const std::vector<poly> generators{(x() - y()) * (x() * x() + y() * y() - c(1)), z()};
  const auto components = varietas::irreducible_components(generators);
  ASSERT_EQ(components.size(), 2u);
  EXPECT_TRUE(has_component(components, {x() - y(), z()}));
  EXPECT_TRUE(has_component(components, {x() * x() + y() * y() - c(1), z()}));
  expect_exact_union(generators, components);

  const std::vector<poly> mixed{x() * y(), x() * z()};
  const auto plane_and_line = varietas::irreducible_components(mixed);
  ASSERT_EQ(plane_and_line.size(), 2u);
  EXPECT_EQ(plane_and_line[0].dimension.dimension, 2u);
  EXPECT_EQ(plane_and_line[1].dimension.dimension, 1u);
  EXPECT_TRUE(has_component(plane_and_line, {x()}));
  EXPECT_TRUE(has_component(plane_and_line, {y(), z()}));
}

// Three pairwise skew lines lie on a cubic surface's worth of quadrics, and
// the reduced basis of their ideal has no element that factors, so the split
// along factors sees one piece.
TEST(Components, ThreeSkewLinesThatNoBasisElementSeparates) {
  const std::vector<poly> l1{y() - x(), z() - c(2) * x() - c(1)};
  const std::vector<poly> l2{y() + x() - c(1), z() - c(3) * x()};
  const std::vector<poly> l3{x() - c(2) * y() - c(1), z() + y() - c(2)};
  const auto generators = product(product(l1, l2), l3);
  for (const auto& g : varietas::groebner_basis(generators)) {
    EXPECT_EQ(varietas::factor(g).factors.size(), 1u);
  }
  EXPECT_EQ(varietas::decompose(generators).size(), 1u);

  varietas::component_statistics statistics;
  const auto components = varietas::irreducible_components(generators, &statistics);
  ASSERT_EQ(components.size(), 3u);
  for (const auto& line : {l1, l2, l3}) {
    EXPECT_TRUE(has_component(components, line));
  }
  for (const auto& k : components) {
    EXPECT_EQ(k.dimension.dimension, 1u);
  }
  expect_exact_union(generators, components);
}

// Two pairs of points, (+-sqrt 2, ...) and (..., +-sqrt 3, ...), each pair one
// orbit over Q and the two pairs different orbits.
TEST(Components, TwoPairsOfPointsEachDefinedOverQ) {
  const std::vector<poly> p1{x() * x() - c(2), y() - x() - c(1), z() - c(2) * x() + y()};
  const std::vector<poly> p2{y() * y() - c(3), x() - c(2) * y() + c(1), z() + x() + y()};
  const auto generators = product(p1, p2);
  EXPECT_EQ(varietas::decompose(generators).size(), 1u);

  const auto components = varietas::irreducible_components(generators);
  ASSERT_EQ(components.size(), 2u);
  EXPECT_TRUE(has_component(components, p1));
  EXPECT_TRUE(has_component(components, p2));
  for (const auto& k : components) {
    EXPECT_EQ(k.dimension.dimension, 0u);
    EXPECT_EQ(varietas::standard_monomials(k.basis).dimension(), 2u);
    EXPECT_TRUE(one_orbit(k.basis));
  }
  expect_exact_union(generators, components);
}

// x^4 - 3x^2 + 9 = (x^2 + 3x + 3)(x^2 - 3x + 3), and with y = x^2 the reduced
// basis is in terms of y, where nothing factors. x^4 + 3x^2 + 9 is a different
// matter: (x^2 + sqrt 3 x + 3)(x^2 - sqrt 3 x + 3), irreducible over Q, one
// component of four points.
TEST(Components, AQuarticWhoseFactorsOnlyTheComponentsShow) {
  const std::vector<poly> splits{x() * x() * x() * x() - c(3) * x() * x() + c(9), y() - x() * x(), z()};
  const auto two = varietas::irreducible_components(splits);
  ASSERT_EQ(two.size(), 2u);
  EXPECT_TRUE(has_component(two, {x() * x() + c(3) * x() + c(3), y() + c(3) * x() + c(3), z()}));
  EXPECT_TRUE(has_component(two, {x() * x() - c(3) * x() + c(3), y() - c(3) * x() + c(3), z()}));
  for (const auto& k : two) {
    EXPECT_TRUE(one_orbit(k.basis));
  }
  expect_exact_union(splits, two);

  const std::vector<poly> whole{x() * x() * x() * x() + c(3) * x() * x() + c(9), y() - x() * x(), z()};
  const auto one = varietas::irreducible_components(whole);
  ASSERT_EQ(one.size(), 1u);
  EXPECT_EQ(varietas::standard_monomials(one[0].basis).dimension(), 4u);
  EXPECT_TRUE(one_orbit(one[0].basis));
}

// The points of the twisted cubic where z is 1, 8 or a square root of 27: the
// six pieces the split along factors finds are already the components.
TEST(Components, PointsOnATwistedCubic) {
  using lpoly = varietas::polynomial<rational, 3, varietas::lex>;
  const lpoly X = lpoly::variable(0);
  const lpoly Y = lpoly::variable(1);
  const lpoly Z = lpoly::variable(2);
  const auto k = [](std::int64_t n) { return lpoly::constant(rational(n)); };
  const std::vector<lpoly> generators{X * X - Y, X * Y - Z,
                                      (Z - k(1)) * (Z - k(8)) * (Z * Z - k(27))};
  const auto components = varietas::irreducible_components(generators);
  ASSERT_EQ(components.size(), 6u);
  std::vector<std::size_t> points;
  for (const auto& piece : components) {
    EXPECT_EQ(piece.dimension.dimension, 0u);
    points.push_back(varietas::standard_monomials(piece.basis).dimension());
  }
  std::sort(points.begin(), points.end());
  EXPECT_EQ(points, (std::vector<std::size_t>{1, 1, 2, 2, 2, 4}));
}

// Over Q: two planes over Q(sqrt 2), neither defined over Q.
TEST(Components, AComponentOverQMayBeSeveralOverAnExtension) {
  const std::vector<poly> generators{y() * y() - c(2) * x() * x()};
  const auto components = varietas::irreducible_components(generators);
  ASSERT_EQ(components.size(), 1u);
  EXPECT_EQ(components[0].dimension.dimension, 2u);
}

TEST(Components, AnEmptyVarietyHasNoneAndTheWholeSpaceIsOne) {
  EXPECT_TRUE(varietas::irreducible_components(
                  std::vector<poly>{x() * y(), x() - c(1), y() - c(1)})
                  .empty());
  const auto all = varietas::irreducible_components(std::vector<poly>{});
  ASSERT_EQ(all.size(), 1u);
  EXPECT_EQ(all[0].dimension.dimension, 3u);
}

}  // namespace
