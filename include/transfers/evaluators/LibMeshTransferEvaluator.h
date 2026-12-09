#pragma once

#include "MooseTypes.h"
#include "fvCFD_moose.h"
#include <vector>

class FEProblemBase;
namespace libMesh
{
class MeshBase;
}

/// Distributed typed source evaluation, independent of destination geometry and field ownership.
template <typename T>
class LibMeshTransferEvaluator
{
public:
  virtual ~LibMeshTransferEvaluator() = default;

  /// Collective: fill the borrowed field in source-frame point order, without resizing it.
  /// All ranks participate, including ranks with empty destinations. Global misses are errors.
  virtual void evaluate(const std::vector<Point> & points, Foam::Field<T> & destination) const = 0;

protected:
  /// Select the source mesh used to locate query points, using the displaced mesh when requested.
  static libMesh::MeshBase & getSourceMesh(FEProblemBase & problem, bool use_displaced);
};

extern template class LibMeshTransferEvaluator<Foam::scalar>;
extern template class LibMeshTransferEvaluator<Foam::vector>;
