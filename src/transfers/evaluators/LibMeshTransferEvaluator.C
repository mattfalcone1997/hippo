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
typename LibMeshTransferEvaluator<T>::PackedContribution
LibMeshTransferEvaluator<T>::pack(const EvaluationContribution & contribution)
{
  PackedValue components;
  for (unsigned int i = 0; i < components.size(); ++i)
    components[i] = Foam::component(contribution.value, i);
  return {components, contribution.count, contribution.distance_squared, contribution.entity_id};
}

template <typename T>
typename LibMeshTransferEvaluator<T>::EvaluationContribution
LibMeshTransferEvaluator<T>::unpack(const PackedContribution & response)
{
  const auto & [components, count, distance_squared, entity_id] = response;
  T value = Foam::pTraits<T>::zero;
  for (unsigned int i = 0; i < components.size(); ++i)
    Foam::setComponent(value, i) = components[i];
  return {value, count, distance_squared, entity_id};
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

  using PointContributions = std::vector<PackedContribution>;
  std::vector<std::vector<EvaluationContribution>> results(points.size());
  auto gather = [&](processor_id_type,
                    const std::vector<Point> & incoming_points,
                    std::vector<PointContributions> & responses)
  {
    responses.resize(incoming_points.size());
    for (std::size_t i = 0; i < incoming_points.size(); ++i)
    {
      for (const auto & contribution : evaluateLocal(incoming_points[i]))
        if (contribution.count)
          responses[i].push_back(pack(contribution));
    }
  };
  auto accumulate = [&](processor_id_type,
                        const std::vector<Point> &,
                        const std::vector<PointContributions> & responses)
  {
    for (std::size_t i = 0; i < responses.size(); ++i)
      for (const auto & response : responses[i])
        accumulateContribution(results[i], unpack(response));
  };

  PointContributions * dummy = nullptr;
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

  for (std::size_t i = 0; i < results.size(); ++i)
  {
    T value = Foam::pTraits<T>::zero;
    for (const auto & contribution : results[i])
      value += contribution.value;
    destination[i] = value / results[i].size();
  }
}

template <typename T>
void
LibMeshTransferEvaluator<T>::accumulateContribution(
    std::vector<EvaluationContribution> & results,
    const EvaluationContribution & contribution) const
{
  if (!contribution.count)
    return;
  if (results.empty())
    results.emplace_back();
  auto & result = results.front();
  const auto count = result.count + contribution.count;
  result.value = (result.value * result.count + contribution.value) / count;
  result.count = count;
}

template class LibMeshTransferEvaluator<Foam::scalar>;
template class LibMeshTransferEvaluator<Foam::vector>;
