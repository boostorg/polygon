// Boost.Polygon library polygon_rectangle_test.cpp file

//          Copyright Andrii Sydorchuk 2014.
// Distributed under the Boost Software License, Version 1.0.
//    (See accompanying file LICENSE_1_0.txt or copy at
//          http://www.boost.org/LICENSE_1_0.txt)

// See http://www.boost.org for updates, documentation, and revision history.

#include <iostream>
#include <boost/core/lightweight_test.hpp>
#include <boost/polygon/rectangle_concept.hpp>
#include <boost/polygon/rectangle_data.hpp>
#include <boost/polygon/rectangle_traits.hpp>

using namespace boost::polygon;

template <typename interval_type>
void CHECK_INTERVAL_EQUAL(const interval_type& i1, const interval_type& i2) {
  BOOST_TEST_EQ(get(i1, LOW), get(i2, LOW));
  BOOST_TEST_EQ(get(i1, HIGH), get(i2, HIGH));
}

template <typename rectangle_type>
void CHECK_RECT_EQUAL(const rectangle_type& r1, const rectangle_type& r2) {
  CHECK_INTERVAL_EQUAL(horizontal(r1), horizontal(r2));
  CHECK_INTERVAL_EQUAL(vertical(r1), vertical(r2));
}

void rectangle_concept_test1()
{
  typedef rectangle_data<int> rectangle_type;

  rectangle_type rectangle1 = construct<rectangle_type>(-1, -1, 1, 1);
  scale_up(rectangle1, 2);
  CHECK_RECT_EQUAL(construct<rectangle_type>(-2, -2, 2, 2), rectangle1);

  scale_down(rectangle1, 2);
  CHECK_RECT_EQUAL(construct<rectangle_type>(-1, -1, 1, 1), rectangle1);
}

// Regression for issue #82: the reporter identified the missing consider_touch
// argument in the rectangle/rectangle overload.
typedef rectangle_data<int> test_rectangle;

int named_coordinate_errors(const test_rectangle& a,
                            const test_rectangle& b) {
  return (get(horizontal(a), LOW) != get(horizontal(b), LOW)) +
         (get(horizontal(a), HIGH) != get(horizontal(b), HIGH)) +
         (get(vertical(a), LOW) != get(vertical(b), LOW)) +
         (get(vertical(a), HIGH) != get(vertical(b), HIGH));
}

void CHECK_RECT_INTERSECTION(int case_id, int (&totals)[4],
                             const test_rectangle& first,
                             const test_rectangle& second,
                             bool strict_overlap, bool inclusive_overlap,
                             const test_rectangle& expected) {
  for (int order = 0; order != 2; ++order) {
    const test_rectangle& a = order == 0 ? first : second;
    const test_rectangle& b = order == 0 ? second : first;
    for (int mode = 0; mode != 3; ++mode) {
      test_rectangle lhs = a, rhs = b;
      const bool accepted = mode == 0 ? strict_overlap : inclusive_overlap;
      const bool predicate = mode == 0 ? intersects(lhs, rhs, false) :
                             mode == 1 ? intersects(lhs, rhs, true) :
                                         intersects(lhs, rhs);
      const bool actual = mode == 0 ? intersect(lhs, rhs, false) :
                          mode == 1 ? intersect(lhs, rhs, true) :
                                      intersect(lhs, rhs);
      const int errors[4] = {
        predicate != accepted, actual != accepted,
        named_coordinate_errors(lhs, accepted ? expected : a),
        named_coordinate_errors(rhs, b)
      };
      for (int k = 0; k != 4; ++k) totals[k] += errors[k];
      std::cout << "polygon82 named case=" << case_id << " order=" << order
                << " mode=" << mode << " errors=" << errors[0] << ","
                << errors[1] << "," << errors[2] << "," << errors[3] << '\n';
    }
  }
}

void rectangle_intersection_touch_test() {
  const test_rectangle a = construct<test_rectangle>(0, 0, 4, 4);
  int totals[4] = {0, 0, 0, 0};
  CHECK_RECT_INTERSECTION(0, totals, a, construct<test_rectangle>(4, 2, 7, 6),
                          false, true, construct<test_rectangle>(4, 2, 4, 4));
  CHECK_RECT_INTERSECTION(1, totals, a, construct<test_rectangle>(2, 4, 6, 7),
                          false, true, construct<test_rectangle>(2, 4, 4, 4));
  CHECK_RECT_INTERSECTION(2, totals, a, construct<test_rectangle>(4, 4, 7, 7),
                          false, true, construct<test_rectangle>(4, 4, 4, 4));
  CHECK_RECT_INTERSECTION(3, totals, a, construct<test_rectangle>(2, 1, 6, 3),
                          true, true, construct<test_rectangle>(2, 1, 4, 3));
  CHECK_RECT_INTERSECTION(4, totals, a, construct<test_rectangle>(5, 1, 7, 3),
                          false, false, a);
  std::cout << "polygon82 named totals=" << totals[0] << "," << totals[1]
            << "," << totals[2] << "," << totals[3] << '\n';
  BOOST_TEST_EQ(totals[0], 0);
  BOOST_TEST_EQ(totals[1], 0);
  BOOST_TEST_EQ(totals[2], 0);
  BOOST_TEST_EQ(totals[3], 0);
}

bool rectangle_coordinates_equal(const test_rectangle& a,
                                 const test_rectangle& b) {
  return get(horizontal(a), LOW) == get(horizontal(b), LOW) &&
         get(horizontal(a), HIGH) == get(horizontal(b), HIGH) &&
         get(vertical(a), LOW) == get(vertical(b), LOW) &&
         get(vertical(a), HIGH) == get(vertical(b), HIGH);
}

void rectangle_intersection_exhaustive_test() {
  // All positive-area rectangles over four fixed integer endpoints.
  int total = 0, proper = 0, edge = 0, corner = 0, disjoint = 0;
  int predicate_errors[3] = {0, 0, 0};
  int return_errors[3] = {0, 0, 0};
  int destination_errors[3] = {0, 0, 0};
  int rhs_errors[3] = {0, 0, 0};
  for (int ax0 = -1; ax0 < 2; ++ax0)
  for (int ax1 = ax0 + 1; ax1 <= 2; ++ax1)
  for (int ay0 = -1; ay0 < 2; ++ay0)
  for (int ay1 = ay0 + 1; ay1 <= 2; ++ay1)
  for (int bx0 = -1; bx0 < 2; ++bx0)
  for (int bx1 = bx0 + 1; bx1 <= 2; ++bx1)
  for (int by0 = -1; by0 < 2; ++by0)
  for (int by1 = by0 + 1; by1 <= 2; ++by1) {
    ++total;
    const int lx = ax0 > bx0 ? ax0 : bx0;
    const int ux = ax1 < bx1 ? ax1 : bx1;
    const int ly = ay0 > by0 ? ay0 : by0;
    const int uy = ay1 < by1 ? ay1 : by1;
    const bool strict = lx < ux && ly < uy;
    const bool inclusive = lx <= ux && ly <= uy;
    if (strict) ++proper;
    else if (!inclusive) ++disjoint;
    else if (lx == ux && ly == uy) ++corner;
    else ++edge;

    const test_rectangle a = construct<test_rectangle>(ax0, ay0, ax1, ay1);
    const test_rectangle b = construct<test_rectangle>(bx0, by0, bx1, by1);
    for (int mode = 0; mode != 3; ++mode) {
      test_rectangle lhs = a, rhs = b;
      const bool expected = mode == 0 ? strict : inclusive;
      const bool predicate = mode == 0 ? intersects(lhs, rhs, false) :
                             mode == 1 ? intersects(lhs, rhs, true) :
                                         intersects(lhs, rhs);
      if (predicate != expected) ++predicate_errors[mode];
      const bool actual = mode == 0 ? intersect(lhs, rhs, false) :
                          mode == 1 ? intersect(lhs, rhs, true) :
                                      intersect(lhs, rhs);
      if (actual != expected) ++return_errors[mode];
      const test_rectangle destination =
          expected ? construct<test_rectangle>(lx, ly, ux, uy) : a;
      if (!rectangle_coordinates_equal(lhs, destination))
        ++destination_errors[mode];
      if (!rectangle_coordinates_equal(rhs, b)) ++rhs_errors[mode];
    }
  }
  std::cout << "polygon82 exhaustive total=" << total
            << " proper=" << proper << " edge=" << edge
            << " corner=" << corner << " disjoint=" << disjoint;
  for (int mode = 0; mode != 3; ++mode)
    std::cout << " mode" << mode << "=" << predicate_errors[mode] << ","
              << return_errors[mode] << "," << destination_errors[mode]
              << "," << rhs_errors[mode];
  std::cout << '\n';
  BOOST_TEST_EQ(total, 1296);
  BOOST_TEST_EQ(proper, 676);
  BOOST_TEST_EQ(edge, 416);
  BOOST_TEST_EQ(corner, 64);
  BOOST_TEST_EQ(disjoint, 140);
  for (int mode = 0; mode != 3; ++mode) {
    BOOST_TEST_EQ(predicate_errors[mode], 0);
    BOOST_TEST_EQ(return_errors[mode], 0);
    BOOST_TEST_EQ(destination_errors[mode], 0);
    BOOST_TEST_EQ(rhs_errors[mode], 0);
  }
}

int main()
{
    rectangle_concept_test1();
    rectangle_intersection_touch_test();
    rectangle_intersection_exhaustive_test();
    return boost::report_errors();
}
