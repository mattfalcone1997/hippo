#include "LibMeshTransferEvaluator.h"
#include "FEProblemBase.h"
#include "DisplacedProblem.h"
#include "libmesh/equation_systems.h"
#include "libmesh/parallel_algebra.h"
#include <map>

template <typename T>
libMesh::MeshBase &
LibMeshTransferEvaluator<T>::getSourceMesh(FEProblemBase & problem, bool use_displaced)
{
  if (use_displaced && !problem.getDisplacedProblem())
    mooseError("No displaced problem to provide displaced source geometry.");
  auto & equations = use_displaced ? problem.getDisplacedProblem()->es() : problem.es();
  return equations.get_mesh();
}

template <typename T>
void
LibMeshTransferEvaluator<T>::evaluate(const std::vector<Point> & points,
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
  std::vector<std::vector<Evaluation<T>>> results(points.size());
  auto gather = [&](processor_id_type,
                    const std::vector<Point> & incoming_points,
                    std::vector<std::vector<Evaluation<T>>> & responses)
  {
    responses.resize(incoming_points.size());

    for (std::size_t i = 0; i < incoming_points.size(); ++i)
      responses[i] = evaluateLocal(incoming_points[i]);
  };

  auto accumulate = [&](processor_id_type,
                        const std::vector<Point> &,
                        const std::vector<std::vector<Evaluation<T>>> & responses)
  {
    for (std::size_t i = 0; i < responses.size(); ++i)
      for (const auto & response : responses[i])
        accumulateContribution(results[i], response);
  };

  std::vector<Evaluation<T>> * dummy = nullptr;
  libMesh::Parallel::pull_parallel_vector_data(_communicator, requests, gather, accumulate, dummy);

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

  // Divide the retained sums by the total number of source values for each point.
  for (std::size_t i = 0; i < results.size(); ++i)
  {
    T sum = Foam::pTraits<T>::zero;
    std::size_t count = 0;
    for (const auto & contribution : results[i])
    {
      sum += contribution.value;
      count += contribution.count;
    }
    destination[i] = sum / count;
  }
}

template class LibMeshTransferEvaluator<Foam::scalar>;
template class LibMeshTransferEvaluator<Foam::vector>;
