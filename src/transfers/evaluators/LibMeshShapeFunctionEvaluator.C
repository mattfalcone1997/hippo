#include "LibMeshShapeFunctionEvaluator.h"
#include "libmesh/elem.h"
#include "libmesh/system.h"
#include "libmesh/mesh_base.h"
#include "libmesh/variable.h"

template <typename T>
LibMeshShapeFunctionEvaluator<T>::LibMeshShapeFunctionEvaluator(
    LibMeshVariableAccessor<T> source,
    FEProblemBase & problem,
    bool use_displaced,
    const libMesh::Parallel::Communicator & communicator)
  : LibMeshShapeFunctionEvaluator(source, getSourceMesh(problem, use_displaced), communicator)
{
}

template <typename T>
LibMeshShapeFunctionEvaluator<T>::LibMeshShapeFunctionEvaluator(
    LibMeshVariableAccessor<T> source,
    libMesh::MeshBase & geometry,
    const libMesh::Parallel::Communicator & communicator)
  : EvaluatorBase(source, communicator),
    _point_locator(geometry.sub_point_locator()),
    _source_processor_id(source.system().get_mesh().processor_id())
{
  _point_locator->enable_out_of_mesh_mode();
}

template <typename T>
std::vector<ShapeEvaluation<T>>
LibMeshShapeFunctionEvaluator<T>::evaluateLocal(const Point & point) const
{
  ShapeEvaluation<T> local_contribution;
  for (const auto * elem : findCandidateElements(point))
  {
    // Only the owning rank contributes, so ghost elements are not counted twice.
    if (!elem || elem->processor_id() != _source_processor_id)
      continue;
    if (!elem->contains_point(point))
      continue;

    // At an interface, C^0 fields agree across elements, while discontinuous fields
    // can have a different value in each element. Keep the sum and count so every containing
    // element has equal weight in the average across ranks.
    local_contribution.sum += _source.elementValue(*elem, point);
    ++local_contribution.count;
  }
  if (local_contribution.count == 0)
    return {};
  return {local_contribution};
}

template <typename T>
void
LibMeshShapeFunctionEvaluator<T>::accumulateContribution(
    std::vector<ShapeEvaluation<T>> & results, const ShapeEvaluation<T> & contribution) const
{
  if (results.empty())
    results.emplace_back();
  auto & result = results.front();
  result.sum += contribution.sum;
  result.count += contribution.count;
}

template <typename T>
T
LibMeshShapeFunctionEvaluator<T>::finalize(const std::vector<ShapeEvaluation<T>> & results) const
{
  const auto & result = results.front();
  return result.sum / result.count;
}

template <typename T>
std::set<const libMesh::Elem *>
LibMeshShapeFunctionEvaluator<T>::findCandidateElements(const Point & point) const
{
  // An empty block restriction means the source variable is defined on every block.
  const auto & source_blocks = _source.system().variable(_source.variable()).active_subdomains();
  std::set<const libMesh::Elem *> candidate_elements;
  (*_point_locator)(point, candidate_elements, source_blocks.empty() ? nullptr : &source_blocks);
  return candidate_elements;
}

template class LibMeshShapeFunctionEvaluator<Foam::scalar>;
template class LibMeshShapeFunctionEvaluator<Foam::vector>;
