#pragma once

#include "LibMeshTransferEvaluator.h"
#include "libmesh/point_locator_base.h"
#include <memory>
#include <set>

/// Locate containing owned elements and average their reconstructed field values.
template <typename T>
class LibMeshShapeFunctionEvaluator : public LibMeshTransferEvaluator<T>
{
public:
  LibMeshShapeFunctionEvaluator(LibMeshVariableAccessor<T> source,
                                FEProblemBase & problem,
                                bool use_displaced,
                                const libMesh::Parallel::Communicator & communicator);
  /// Own the reader, borrowing its source system and matching geometry for the evaluator lifetime.
  LibMeshShapeFunctionEvaluator(LibMeshVariableAccessor<T> source,
                                libMesh::MeshBase & geometry,
                                const libMesh::Parallel::Communicator & communicator);

protected:
  using EvaluatorBase = LibMeshTransferEvaluator<T>;
  using EvaluatorBase::_source;
  using EvaluatorBase::getSourceMesh;
  std::vector<Evaluation<T>> evaluateLocal(const Point & point) const override;
  /// Accumulate element sums and counts for the query point.
  void accumulateContribution(std::vector<Evaluation<T>> & results,
                              const Evaluation<T> & contribution) const override;

private:
  /// Query the locator within the source variable's active blocks.
  std::set<const libMesh::Elem *> findCandidateElements(const Point & point) const;

  std::unique_ptr<libMesh::PointLocatorBase> _point_locator;
  const processor_id_type _source_processor_id;
};

extern template class LibMeshShapeFunctionEvaluator<Foam::scalar>;
extern template class LibMeshShapeFunctionEvaluator<Foam::vector>;
