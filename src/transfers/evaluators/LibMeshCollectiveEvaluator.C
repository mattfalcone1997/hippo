#include "LibMeshCollectiveEvaluator.h"
#include "MooseError.h"
#include "NearestEvaluation.h"
#include "ShapeEvaluation.h"
#include "libmesh/parallel_algebra.h"
#include <cstddef>
#include <map>

template <typename T, typename Evaluation>
void
LibMeshCollectiveEvaluator<T, Evaluation>::evaluate(const std::vector<Point> & points,
                                                    Foam::Field<T> & destination) const
{
  bool size_mismatch = static_cast<std::size_t>(destination.size()) != points.size();
  _communicator.max(size_mismatch);
  if (size_mismatch)
    mooseError("Destination field size must match the evaluation point count on every rank.");

  std::map<processor_id_type, std::vector<Point>> requests;
  if (!points.empty())
    for (processor_id_type pid = 0; pid < _communicator.size(); ++pid)
      requests.emplace(pid, points);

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

  auto accumulate = [&](processor_id_type,
                        const std::vector<Point> &,
                        const std::vector<std::vector<Evaluation>> & responses)
  {
    for (std::size_t i = 0; i < responses.size(); ++i)
      for (const auto & response : responses[i])
        accumulateContribution(results[i], response);
  };

  const std::vector<Evaluation> * response_type = nullptr;
  libMesh::Parallel::pull_parallel_vector_data(
      _communicator, requests, gather, accumulate, response_type);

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
