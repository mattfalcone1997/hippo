#include "LibMeshCollectiveEvaluator.h"
#include "MooseError.h"
#include "NearestEvaluation.h"
#include "ShapeEvaluation.h"
#include "libmesh/parallel_algebra.h"
#include <cstddef>
#include <map>

template <typename T, typename Evaluation>
void
LibMeshCollectiveEvaluator<T, Evaluation>::gatherSourceBoundingBox(
    const libMesh::BoundingBox & local_box)
{
  // TIMPI can gather the two corners as a pair of points and BoundingBox can be constructed using
  // them.
  std::vector<std::pair<Point, Point>> rank_corners;
  _communicator.allgather(static_cast<const std::pair<Point, Point> &>(local_box), rank_corners);
  _source_bounding_boxes.assign(rank_corners.begin(), rank_corners.end());
}

template <typename T, typename Evaluation>
void
LibMeshCollectiveEvaluator<T, Evaluation>::groupPointsByRank(
    const std::vector<Point> & points,
    std::map<processor_id_type, std::vector<Point>> & points_by_rank,
    std::vector<std::vector<std::size_t>> & indices_by_rank) const
{
  if (points.empty())
    return;

  indices_by_rank.resize(_source_bounding_boxes.size());
  std::vector<std::vector<Point>> rank_points(_source_bounding_boxes.size());
  std::vector<processor_id_type> ranks;
  // Each rank uses the gathered boxes to route its own queries.
  for (std::size_t i = 0; i < points.size(); ++i)
  {
    // Select the ranks that may contribute to this point.
    selectSourceRanks(points[i], _source_bounding_boxes, ranks);
    for (const auto pid : ranks)
    {
      // Keep points and destination indices in the same order to place replies correctly.
      rank_points[pid].push_back(points[i]);
      indices_by_rank[pid].push_back(i);
    }
  }

  for (processor_id_type pid = 0; pid < rank_points.size(); ++pid)
    if (!rank_points[pid].empty())
      points_by_rank.emplace(pid, std::move(rank_points[pid]));
}

template <typename T, typename Evaluation>
void
LibMeshCollectiveEvaluator<T, Evaluation>::evaluate(const std::vector<Point> & points,
                                                    Foam::Field<T> & destination) const
{
  if (static_cast<std::size_t>(destination.size()) != points.size())
    mooseError("Destination field size must match the local evaluation point count.");

  std::map<processor_id_type, std::vector<Point>> points_by_rank;
  std::vector<std::vector<std::size_t>> indices_by_rank;
  groupPointsByRank(points, points_by_rank, indices_by_rank);

  // Collect responses from all ranks and merge them per query point.
  std::vector<std::vector<Evaluation>> results(points.size());
  auto gather = [&](processor_id_type,
                    const std::vector<Point> & incoming_points,
                    std::vector<std::vector<Evaluation>> & responses)
  {
    responses.resize(incoming_points.size());

    for (std::size_t i = 0; i < incoming_points.size(); ++i)
      responses[i] = evaluateLocal(incoming_points[i]);
  };

  auto accumulate = [&](processor_id_type pid,
                        const std::vector<Point> &,
                        const std::vector<std::vector<Evaluation>> & responses)
  {
    for (std::size_t i = 0; i < responses.size(); ++i)
    {
      // Replies are in request order, so recover the original destination index.
      const auto index = indices_by_rank[pid][i];
      for (const auto & response : responses[i])
        accumulateContribution(results[index], response);
    }
  };

  const std::vector<Evaluation> * response_type = nullptr;
  libMesh::Parallel::pull_parallel_vector_data(
      _communicator, points_by_rank, gather, accumulate, response_type);

  // Synchronize misses before any rank can start another collective evaluation.
  std::size_t missing_index = results.size();
  for (std::size_t i = 0; i < results.size(); ++i)
    if (results[i].empty())
    {
      missing_index = i;
      break;
    }
  bool missing = missing_index != results.size();
  _communicator.max(missing);
  if (missing)
  {
    if (missing_index != results.size())
      mooseError("No source sample contributed to source-frame point ",
                 points[missing_index],
                 " (local request ",
                 missing_index,
                 ", rank ",
                 _communicator.rank(),
                 ").");
    mooseError("No source sample contributed to a requested point on another rank.");
  }

  for (std::size_t i = 0; i < results.size(); ++i)
    destination[i] = finalize(results[i]);
}

template class LibMeshCollectiveEvaluator<Foam::scalar, ShapeEvaluation<Foam::scalar>>;
template class LibMeshCollectiveEvaluator<Foam::vector, ShapeEvaluation<Foam::vector>>;
template class LibMeshCollectiveEvaluator<Foam::scalar, NearestEvaluation<Foam::scalar>>;
template class LibMeshCollectiveEvaluator<Foam::vector, NearestEvaluation<Foam::vector>>;
