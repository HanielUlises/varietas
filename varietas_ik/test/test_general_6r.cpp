// The elimination of Raghavan and Roth on six-joint arms in the frames of
// their descriptions, checked exactly over Q.
//
// Four claims. The fourteen quantities are of degree one in each joint, in
// any frame, so the tensors interpolated from three angles reproduce them
// everywhere. At the pose of a rational configuration, the configuration's
// monomials are in the kernel of Sigma at its own kept tangent, exactly, for a
// cut either way round the loop. The formulation finds cuts with one root for
// each configuration, sixteen on a general arm and eight on an arm of
// Universal Robots' shape and on one with an orthogonal spherical wrist, and
// the textbook cut is not among them on the last two, which is why the cuts
// are searched. Where no cut is exact, as on a spherical wrist with skewed
// axes, it settles for one whose extra roots are counted.

#include <array>
#include <cstddef>
#include <vector>

#include <gtest/gtest.h>

#include "varietas/ik/general_6r.hpp"

#include "arms.hpp"

namespace {

using varietas::make_rational;
using varietas::rational;
namespace six_r = varietas::ik::six_r;

using turn = six_r::turn<rational>;

std::array<rational, 6> sample_tangents() {
  return {make_rational(1, 2),  make_rational(-1, 3), make_rational(2, 5),
          make_rational(1, 4),  make_rational(-2, 3), make_rational(3, 7)};
}

// Every cut, on the general arm: the tensors agree with the quantities they
// were interpolated from at angles they were not sampled at.
TEST(GeneralSixR, TheQuantitiesAreOfDegreeOneInEachJointInAnyFrame) {
  const auto arm = varietas_test::general_six().fold_fixed_joints();
  const auto t = sample_tangents();
  const auto target = six_r::forward(arm, t);
  for (const auto& arr : six_r::all_arrangements()) {
    const auto l = six_r::loop_of(arm, arr.reversed);
    const auto pose = six_r::loop_pose(target, arr.reversed);

    const auto lhs = six_r::lhs_tensor(l, arr);
    const auto kept = arr.lhs_joints();
    const std::size_t first = arr.stripped - 3;
    std::array<turn, 3> in_loop_order;
    std::array<turn, 3> in_tensor_order;
    for (std::size_t k = 0; k < 3; ++k) {
      const turn u = six_r::turn_of_tangent(rational(t[k] + make_rational(static_cast<long>(k) + 1, 7)));
      in_tensor_order[k] = u;
      in_loop_order[kept[k] - first] = u;
    }
    EXPECT_EQ(six_r::evaluate_lhs(lhs, in_tensor_order),
              six_r::lhs_values(l, arr.stripped, in_loop_order));

    const auto rhs = six_r::rhs_tensor(l, arr, pose);
    const turn a = six_r::turn_of_tangent(make_rational(5, 11));
    const turn b = six_r::turn_of_tangent(make_rational(-7, 6));
    const auto joints = arr.rhs_joints();
    const bool wraps = joints[0] < arr.stripped && joints[1] > arr.stripped;
    EXPECT_EQ(six_r::evaluate_rhs(rhs, {a, b}),
              wraps ? six_r::rhs_values(l, arr.stripped, pose, {b, a})
                    : six_r::rhs_values(l, arr.stripped, pose, {a, b}));
  }
}

// Sigma(x) m = 0 at the configuration that produced the pose, exactly.
void configuration_is_in_the_kernel(const varietas::chain<rational>& arm,
                                    const six_r::arrangement& arr) {
  const auto t = sample_tangents();
  const auto l = six_r::loop_of(arm, arr.reversed);
  const auto pose = six_r::loop_pose(six_r::forward(arm, t), arr.reversed);
  const auto lhs = six_r::lhs_tensor(l, arr);
  const auto rhs = six_r::rhs_tensor(l, arr, pose);
  const auto w = six_r::left_null_space(rhs);
  ASSERT_EQ(w.size(), 6u);
  const auto s = six_r::sigma(lhs, rhs, w);

  const auto joints = arr.lhs_joints();
  const rational x = t[arr.arm_joint(joints[0])];
  const rational xa = t[arr.arm_joint(joints[1])];
  const rational xb = t[arr.arm_joint(joints[2])];
  std::array<rational, 12> m;
  for (std::size_t i = 0; i < 4; ++i) {
    for (std::size_t j = 0; j < 3; ++j) {
      rational v = 1;
      for (std::size_t k = 0; k < i; ++k) v *= xa;
      for (std::size_t k = 0; k < j; ++k) v *= xb;
      m[i * 3 + j] = v;
    }
  }
  for (std::size_t r = 0; r < 12; ++r) {
    rational v = 0;
    for (std::size_t c = 0; c < 12; ++c) {
      v += (s[0][r * 12 + c] + x * (s[1][r * 12 + c] + x * s[2][r * 12 + c])) * m[c];
    }
    EXPECT_EQ(v, rational(0)) << "row " << r;
  }
}

TEST(GeneralSixR, TheConfigurationIsInTheKernelAtItsOwnTangent) {
  const auto arm = varietas_test::general_six().fold_fixed_joints();
  configuration_is_in_the_kernel(arm, six_r::arrangement{});
  configuration_is_in_the_kernel(arm, six_r::arrangement{true, 4, 1, true});
  configuration_is_in_the_kernel(arm, six_r::arrangement{false, 3, 2, false});
}

bool contains(const std::vector<six_r::arrangement>& list, const six_r::arrangement& a) {
  for (const auto& b : list) {
    if (b == a) {
      return true;
    }
  }
  return false;
}

// Exact exactly when the kept joint is the first of the left side: twelve of
// the 36. The others keep eight roots that are not configurations.
TEST(GeneralSixR, AGeneralArmHasSixteenFoundExactlyByTwelveCuts) {
  const auto f = varietas::ik::formulate_general_6r(varietas_test::general_six());
  ASSERT_TRUE(f.ok()) << varietas::ik::to_string(f.status);
  EXPECT_EQ(f.configurations, 16u);
  ASSERT_EQ(f.admissible.size(), 36u);
  EXPECT_EQ(f.lhs.size(), f.admissible.size());
  EXPECT_EQ(f.admissible.front(), six_r::arrangement{});
  for (std::size_t k = 0; k < f.admissible.size(); ++k) {
    EXPECT_EQ(f.exact(k), f.admissible[k].eigen == 0);
    EXPECT_EQ(f.roots[k], f.exact(k) ? 16u : 24u);
  }
}

TEST(GeneralSixR, AnArmOfUniversalRobotsShapeNeedsAnotherCut) {
  const auto f = varietas::ik::formulate_general_6r(varietas_test::ur_style_six());
  ASSERT_TRUE(f.ok()) << varietas::ik::to_string(f.status);
  EXPECT_EQ(f.configurations, 8u);
  EXPECT_FALSE(contains(f.admissible, six_r::arrangement{}));
  EXPECT_TRUE(f.exact(0));
}

TEST(GeneralSixR, AnOrthogonalSphericalWristIsFoundExactlyByOtherCuts) {
  const auto f = varietas::ik::formulate_general_6r(varietas_test::industrial_six());
  ASSERT_TRUE(f.ok()) << varietas::ik::to_string(f.status);
  EXPECT_EQ(f.configurations, 8u);
  EXPECT_FALSE(contains(f.admissible, six_r::arrangement{}));
  EXPECT_TRUE(f.exact(0));
}

// The best cut has sixteen roots for eight configurations, and the rest have
// twenty.
TEST(GeneralSixR, ASkewedSphericalWristHasNoExactCut) {
  const auto f = varietas::ik::formulate_general_6r(varietas_test::skewed_wrist_six());
  ASSERT_TRUE(f.ok()) << varietas::ik::to_string(f.status);
  EXPECT_EQ(f.configurations, 8u);
  ASSERT_FALSE(f.admissible.empty());
  EXPECT_EQ(f.roots.front(), 16u);
  for (std::size_t k = 0; k < f.admissible.size(); ++k) {
    EXPECT_FALSE(f.exact(k));
    EXPECT_TRUE(f.roots[k] == 16u || f.roots[k] == 20u) << f.roots[k];
  }
}

TEST(GeneralSixR, RefusesWhatIsNotSixRevoluteJoints) {
  const auto f = varietas::ik::formulate_general_6r(varietas_test::anthropomorphic_three_link());
  EXPECT_EQ(f.status, varietas::ik::general_6r_status::wrong_joints);
}

}  // namespace
