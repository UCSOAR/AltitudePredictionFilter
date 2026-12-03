/// @file KDTree.cpp
/// @author J. Frederico Carvalho
///
/// This is an adaptation of the KD-tree implementation in rosetta code
/// https://rosettacode.org/wiki/K-d_tree
///
/// It is a reimplementation of the C code using C++.  It also includes a few
/// more queries than the original, namely finding all points at a distance
/// smaller than some given distance to a point.

#include "Inc/KDTree.hpp"

#include <algorithm>
#include <iterator>
#include <vector>

namespace {

inline float dist2(const float a[3], std::array<float, 3> const& b) {
  const float dx0 = a[0] - b[0];
  const float dx1 = a[1] - b[1];
  const float dx2 = a[2] - b[2];
  return dx0 * dx0 + dx1 * dx1 + dx2 * dx2;
}

inline bool compare_node_distance(std::pair<int32_t, float> const& a,
                                  std::pair<int32_t, float> const& b) {
  return a.second < b.second;
}

}  // namespace

int32_t KDTree::build_tree_(pointIndexArr::iterator begin,
                            pointIndexArr::iterator end, uint8_t axis) {
  auto const num_points = std::distance(begin, end);
  if (num_points <= 0) {
    return -1;
  }

  auto const middle = begin + num_points / 2;
  std::nth_element(begin, middle, end,
                   [axis](const pointIndex& a, const pointIndex& b) {
                     return a.first[axis] < b.first[axis];
                   });

  const int32_t node_idx = static_cast<int32_t>(nodes_.size());
  nodes_.push_back(FlatKDNode{
      {middle->first[0], middle->first[1], middle->first[2]},
      static_cast<uint32_t>(middle->second),
      -1,
      -1});

  const uint8_t next_axis = (axis == 2) ? 0 : static_cast<uint8_t>(axis + 1);
  const int32_t left_idx = build_tree_(begin, middle, next_axis);
  const int32_t right_idx = build_tree_(middle + 1, end, next_axis);
  nodes_[static_cast<size_t>(node_idx)].left = left_idx;
  nodes_[static_cast<size_t>(node_idx)].right = right_idx;
  return node_idx;
}

KDTree::KDTree(std::vector<std::array<float, 3>> point_array) {
  if (point_array.empty()) {
    return;
  }
  pointIndexArr arr;
  arr.reserve(point_array.size());
  for (size_t i = 0; i < point_array.size(); ++i) {
    arr.emplace_back(point_array[i], i);
  }
  nodes_.reserve(point_array.size());
  build_tree_(arr.begin(), arr.end(), 0);
}

int32_t KDTree::nearest_node_(std::array<float, 3> const& pt) {
  if (nodes_.empty()) {
    return -1;
  }

  int32_t best_idx = (last_nearest_idx_ >= 0) ? last_nearest_idx_ : 0;
  float best_dist2 = dist2(nodes_[static_cast<size_t>(best_idx)].x, pt);

  struct StackEntry {
    int32_t node;
    uint8_t axis;
    float plane_dist2;
  };
  StackEntry stack[64];
  int top = 0;
  stack[top++] = {0, 0, 0.0f};

  while (top > 0) {
    const StackEntry entry = stack[--top];
    if (entry.plane_dist2 >= best_dist2) {
      continue;
    }

    int32_t cur = entry.node;
    uint8_t axis = entry.axis;
    while (cur != -1) {
      const FlatKDNode& n = nodes_[static_cast<size_t>(cur)];
      const float dx0 = n.x[0] - pt[0];
      const float dx1 = n.x[1] - pt[1];
      const float dx2 = n.x[2] - pt[2];
      const float d2 = dx0 * dx0 + dx1 * dx1 + dx2 * dx2;

      if (d2 < best_dist2) {
        best_dist2 = d2;
        best_idx = cur;
      }

      const float diff = n.x[axis] - pt[axis];
      const float diff2 = diff * diff;
      const int32_t close = (diff > 0.0f) ? n.left : n.right;
      const int32_t far = (diff > 0.0f) ? n.right : n.left;
      const uint8_t next_axis = (axis == 2) ? 0 : static_cast<uint8_t>(axis + 1);

      if (far != -1 && diff2 < best_dist2 && top < 64) {
        stack[top++] = {far, next_axis, diff2};
      }

      cur = close;
      axis = next_axis;
    }
  }

  last_nearest_idx_ = best_idx;
  return best_idx;
}

void KDTree::node_query_(
    int32_t branch, std::array<float, 3> const& pt, uint8_t axis,
    size_t num_nearest,
    std::vector<std::pair<int32_t, float>>& k_nearest_buffer) const {
  if (branch < 0) {
    return;
  }
  knearest_(branch, pt, axis, num_nearest, k_nearest_buffer);

  float const dl = dist2(nodes_[static_cast<size_t>(branch)].x, pt);
  auto const node_distance = std::make_pair(branch, dl);
  auto const insert_it =
      std::upper_bound(k_nearest_buffer.begin(), k_nearest_buffer.end(),
                       node_distance, compare_node_distance);
  if (insert_it != k_nearest_buffer.end() ||
      k_nearest_buffer.size() < num_nearest) {
    k_nearest_buffer.insert(insert_it, node_distance);
  }
  while (k_nearest_buffer.size() > num_nearest) {
    k_nearest_buffer.pop_back();
  }
}

void KDTree::knearest_(
    int32_t branch, std::array<float, 3> const& pt, uint8_t axis,
    size_t num_nearest,
    std::vector<std::pair<int32_t, float>>& k_nearest_buffer) const {
  if (branch < 0) {
    return;
  }

  FlatKDNode const& n = nodes_[static_cast<size_t>(branch)];
  float const dx = n.x[axis] - pt[axis];
  float const dx2 = dx * dx;

  int32_t const close_branch = (dx > 0.0f) ? n.left : n.right;
  int32_t const far_branch = (dx > 0.0f) ? n.right : n.left;

  uint8_t const next_axis = (axis == 2) ? 0 : static_cast<uint8_t>(axis + 1);
  node_query_(close_branch, pt, next_axis, num_nearest, k_nearest_buffer);

  if (k_nearest_buffer.size() < num_nearest ||
      dx2 < k_nearest_buffer.back().second) {
    node_query_(far_branch, pt, next_axis, num_nearest, k_nearest_buffer);
  }
}

std::array<float, 3> KDTree::nearest_point(std::array<float, 3> const& pt) {
  const int32_t idx = nearest_node_(pt);
  if (idx < 0) {
    return std::array<float, 3>{};
  }
  const FlatKDNode& n = nodes_[static_cast<size_t>(idx)];
  return {n.x[0], n.x[1], n.x[2]};
}

size_t KDTree::nearest_index(std::array<float, 3> const& pt) {
  const int32_t idx = nearest_node_(pt);
  if (idx < 0) {
    return 0;
  }
  return static_cast<size_t>(nodes_[static_cast<size_t>(idx)].index);
}

pointIndex KDTree::nearest_pointIndex(std::array<float, 3> const& pt) {
  const int32_t idx = nearest_node_(pt);
  if (idx < 0) {
    return pointIndex{{}, 0};
  }
  const FlatKDNode& n = nodes_[static_cast<size_t>(idx)];
  return {std::array<float, 3>{n.x[0], n.x[1], n.x[2]},
          static_cast<size_t>(n.index)};
}

pointIndexArr KDTree::nearest_pointIndices(std::array<float, 3> const& pt,
                                           size_t const& num_nearest) {
  if (nodes_.empty() || num_nearest == 0) {
    return {};
  }

  std::vector<std::pair<int32_t, float>> k_buffer;
  k_buffer.reserve(num_nearest + 1);
  k_buffer.emplace_back(0, dist2(nodes_[0].x, pt));

  knearest_(0, pt, 0, num_nearest, k_buffer);

  pointIndexArr output;
  output.reserve(k_buffer.size());
  for (auto const& entry : k_buffer) {
    FlatKDNode const& n = nodes_[static_cast<size_t>(entry.first)];
    output.emplace_back(std::array<float, 3>{n.x[0], n.x[1], n.x[2]},
                        static_cast<size_t>(n.index));
  }
  return output;
}

std::vector<std::array<float, 3>> KDTree::nearest_points(
    std::array<float, 3> const& pt, size_t const& num_nearest) {
  auto const k_nearest = nearest_pointIndices(pt, num_nearest);
  std::vector<std::array<float, 3>> k_nearest_points;
  k_nearest_points.reserve(k_nearest.size());
  for (pointIndex const& item : k_nearest) {
    k_nearest_points.push_back(item.first);
  }
  return k_nearest_points;
}

indexArr KDTree::nearest_indices(std::array<float, 3> const& pt,
                                 size_t const& num_nearest) {
  auto const k_nearest = nearest_pointIndices(pt, num_nearest);
  indexArr k_nearest_indices;
  k_nearest_indices.reserve(k_nearest.size());
  for (pointIndex const& item : k_nearest) {
    k_nearest_indices.push_back(item.second);
  }
  return k_nearest_indices;
}

void KDTree::neighborhood_(int32_t branch, std::array<float, 3> const& pt,
                           float rad2, uint8_t axis,
                           pointIndexArr& nbh) const {
  if (branch < 0) {
    return;
  }

  FlatKDNode const& n = nodes_[static_cast<size_t>(branch)];
  float const d = dist2(n.x, pt);
  float const dx = n.x[axis] - pt[axis];
  float const dx2 = dx * dx;

  if (d <= rad2) {
    nbh.emplace_back(std::array<float, 3>{n.x[0], n.x[1], n.x[2]},
                     static_cast<size_t>(n.index));
  }

  int32_t const close_branch = (dx > 0.0f) ? n.left : n.right;
  int32_t const far_branch = (dx > 0.0f) ? n.right : n.left;

  uint8_t const next_axis = (axis == 2) ? 0 : static_cast<uint8_t>(axis + 1);
  neighborhood_(close_branch, pt, rad2, next_axis, nbh);
  if (dx2 < rad2) {
    neighborhood_(far_branch, pt, rad2, next_axis, nbh);
  }
}

pointIndexArr KDTree::neighborhood(std::array<float, 3> const& pt,
                                   float const& rad) {
  pointIndexArr nbh;
  if (!nodes_.empty()) {
    neighborhood_(0, pt, rad * rad, 0, nbh);
  }
  return nbh;
}

std::vector<std::array<float, 3>> KDTree::neighborhood_points(
    std::array<float, 3> const& pt, float const& rad) {
  pointIndexArr const nbh = neighborhood(pt, rad);
  std::vector<std::array<float, 3>> nbhp;
  nbhp.reserve(nbh.size());
  for (pointIndex const& item : nbh) {
    nbhp.push_back(item.first);
  }
  return nbhp;
}

indexArr KDTree::neighborhood_indices(std::array<float, 3> const& pt,
                                      float const& rad) {
  pointIndexArr const nbh = neighborhood(pt, rad);
  indexArr nbhi;
  nbhi.reserve(nbh.size());
  for (pointIndex const& item : nbh) {
    nbhi.push_back(item.second);
  }
  return nbhi;
}
