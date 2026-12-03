#pragma once

/// @file KDTree.hpp
/// @author J. Frederico Carvalho
///
/// This is an adaptation of the KD-tree implementation in rosetta code
///  https://rosettacode.org/wiki/K-d_tree
/// It is a reimplementation of the C code using C++.
/// It also includes a few more queries than the original

#include <array>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

/// Array of indices
using indexArr = std::vector<size_t>;

/// Pair of point and Index
using pointIndex = std::pair<std::array<float, 3>, size_t>;

using pointIndexArr = std::vector<pointIndex>;

class KDTree {
 public:
  KDTree() = default;

  /// Build a KDtree
  explicit KDTree(std::vector<std::array<float, 3>> point_array);

  /// Get the point which lies closest to the input point.
  /// @param pt input point.
  std::array<float, 3> nearest_point(std::array<float, 3> const& pt);

  /// Get the index of the point which lies closest to the input point.
  ///
  /// @param pt input point.
  size_t nearest_index(std::array<float, 3> const& pt);

  /// Get the point and its index which lies closest to the input point.
  ///
  /// @param pt input point.
  pointIndex nearest_pointIndex(std::array<float, 3> const& pt);

  /// Get both the point and the index of the points closest to the input
  /// point.
  ///
  /// @param pt input point.
  /// @param num_nearest Number of nearest points to return.
  ///
  /// @returns a vector containing the points and their respective indices
  /// which are at a distance smaller than rad to the input point.
  pointIndexArr nearest_pointIndices(std::array<float, 3> const& pt,
                                     size_t const& num_nearest);

  /// Get the nearest set of points to the given input point.
  ///
  /// @param pt input point.
  /// @param num_nearest Number of nearest points to return.
  ///
  /// @returns a vector containing the points which are at a distance smaller
  /// than rad to the input point.
  std::vector<std::array<float, 3>> nearest_points(std::array<float, 3> const& pt,
                                                 size_t const& num_nearest);

  /// Get the indices of points closest to the input point.
  ///
  /// @param pt input point.
  /// @param num_nearest Number of nearest points to return.
  ///
  /// @returns a vector containing the indices of the points which are at a
  /// distance smaller than rad to the input point.
  indexArr nearest_indices(std::array<float, 3> const& pt,
                           size_t const& num_nearest);

  /// Get both the point and the index of the points which are at a distance
  /// smaller than the input radius to the input point.
  ///
  /// @param pt input point.
  /// @param rad input radius.
  ///
  /// @returns a vector containing the points and their respective indices
  /// which are at a distance smaller than rad to the input point.
  pointIndexArr neighborhood(std::array<float, 3> const& pt, float const& rad);

  /// Get the points that are at a distance to the input point which is
  /// smaller than the input radius.
  ///
  /// @param pt input point.
  /// @param rad input radius.
  ///
  /// @returns a vector containing the points which are at a distance smaller
  /// than rad to the input point.
  std::vector<std::array<float, 3>> neighborhood_points(
      std::array<float, 3> const& pt, float const& rad);

  /// Get the indices of points that are at a distance to the input point
  /// which is smaller than the input radius.
  ///
  /// @param pt input point.
  /// @param rad input radius.
  ///
  /// @returns a vector containing the indices of the points which are at a
  /// distance smaller than rad to the input point.
  indexArr neighborhood_indices(std::array<float, 3> const& pt, float const& rad);

 private:
  struct FlatKDNode {
    float x[3];
    uint32_t index;
    int32_t left;   // -1 if null
    int32_t right;  // -1 if null
  };

  int32_t build_tree_(pointIndexArr::iterator begin,
                      pointIndexArr::iterator end, uint8_t axis);

  int32_t nearest_node_(std::array<float, 3> const& pt);

  void knearest_(int32_t branch, std::array<float, 3> const& pt, uint8_t axis,
                 size_t num_nearest,
                 std::vector<std::pair<int32_t, float>>& k_nearest_buffer) const;

  void node_query_(int32_t branch, std::array<float, 3> const& pt, uint8_t axis,
                   size_t num_nearest,
                   std::vector<std::pair<int32_t, float>>& k_nearest_buffer) const;

  void neighborhood_(int32_t branch, std::array<float, 3> const& pt,
                     float rad2, uint8_t axis, pointIndexArr& nbh) const;

  std::vector<FlatKDNode> nodes_;
  int32_t last_nearest_idx_ = -1;
};
