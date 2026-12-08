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
  : LibMeshTransferEvaluator<T>(source, communicator),
    _point_locator(geometry.sub_point_locator()),
    _source_processor_id(source.system().get_mesh().processor_id())
{
  _point_locator->enable_out_of_mesh_mode();
}

template <typename T>
std::vector<typename LibMeshShapeFunctionEvaluator<T>::EvaluationContribution>
LibMeshShapeFunctionEvaluator<T>::evaluateLocal(const Point & point) const
{
  EvaluationContribution local_contribution;
  for (const auto * elem : findCandidateElements(point))
  {
    // Only the owning rank contributes, so ghost elements are not counted twice.
    if (!elem || elem->processor_id() != _source_processor_id)
      continue;
    if (!elem->contains_point(point))
      continue;

    // Interface points may belong to several elements. Keep their sum and count
    // so the distributed average weights elements equally, rather than ranks.
    local_contribution.value += _source.elementValue(*elem, point);
    ++local_contribution.count;
  }
  return {local_contribution};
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
