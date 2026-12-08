#pragma once

#include "LibMeshVariableAccessor.h"
#include "libmesh/parallel.h"
#include <array>
#include <tuple>
#include <utility>
#include <vector>

namespace libMesh
{
class EquationSystems;
}

/// Distributed typed source evaluation, independent of destination geometry and field ownership.
template <typename T>
class LibMeshTransferEvaluator
{
public:
  /// The source system and communicator must outlive this evaluator.
  LibMeshTransferEvaluator(LibMeshVariableAccessor<T> source,
                           const libMesh::Parallel::Communicator & communicator)
    : _source(std::move(source)), _communicator(communicator)
  {
  }
  virtual ~LibMeshTransferEvaluator() = default;

  /// Collective: fill the borrowed field in source-frame point order, without resizing it.
  /// All ranks participate, including ranks with empty destinations. Global misses are errors.
  void evaluate(const std::vector<Point> & points, Foam::Field<T> & destination) const;

protected:
  /// A source value and the metadata needed to combine it with other evaluations.
  struct EvaluationContribution
  {
    T value = Foam::pTraits<T>::zero;
    unsigned int count = 0;
    Real distance_squared = 0.;
    dof_id_type entity_id = 0;
  };

  LibMeshVariableAccessor<T> _source;

  static libMesh::MeshBase & getSourceMesh(FEProblemBase & problem, bool use_displaced);
  virtual std::vector<EvaluationContribution> evaluateLocal(const Point & point) const = 0;
  /// Combine incoming local sums into an element-count-weighted average.
  virtual void accumulateContribution(std::vector<EvaluationContribution> & results,
                                      const EvaluationContribution & contribution) const;

private:
  using PackedValue = std::array<Real, Foam::pTraits<T>::nComponents>;
  using PackedContribution = std::tuple<PackedValue, unsigned int, Real, dof_id_type>;
  static PackedContribution pack(const EvaluationContribution & contribution);
  static EvaluationContribution unpack(const PackedContribution & response);
  const libMesh::Parallel::Communicator & _communicator;
};

extern template class LibMeshTransferEvaluator<Foam::scalar>;
extern template class LibMeshTransferEvaluator<Foam::vector>;
