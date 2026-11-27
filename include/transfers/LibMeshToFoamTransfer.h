#pragma once

#include "FoamFieldAccessor.h"
#include "LibMeshTransferEvaluator.h"
#include <memory>
#include <string>
#include <vector>

/// Hide value-type selection at the boundary between the MultiApp transfer and typed evaluation.
class LibMeshToFoamTransferBase
{
public:
  virtual ~LibMeshToFoamTransferBase() = default;
  virtual bool hasAccessor() const = 0;
  /// Whether internal storage exists, including a valid zero-sized field.
  virtual bool hasInternalField() const = 0;
  virtual bool hasBoundaryField(const std::string & boundary) const = 0;

  /// Return the fixed local size, error if internal storage is absent.
  virtual Foam::label internalSize() const = 0;
  /// An absent boundary is distinct from a boundary with zero local faces.
  virtual Foam::label boundarySize(const std::string & boundary) const = 0;
  virtual std::vector<std::string> boundaryNames() const = 0;
  virtual void evaluateInternal(const std::vector<Point> & points) const = 0;
  virtual void evaluateBoundary(const std::string & boundary,
                                const std::vector<Point> & points) const = 0;
};

/// Own an evaluator and borrow its matching destination accessor, without search or geometry logic.
template <typename T>
class LibMeshToFoamTransfer : public LibMeshToFoamTransferBase
{
public:
  /// The accessor and its storage must outlive this connection. A null accessor is valid on source-only ranks.
  LibMeshToFoamTransfer(std::unique_ptr<LibMeshTransferEvaluator<T>> evaluator,
                        FoamFieldAccessor<T> * accessor);
  bool hasAccessor() const override { return _accessor; }
  bool hasInternalField() const override;
  bool hasBoundaryField(const std::string & boundary) const override
  {
    return _accessor && _accessor->hasBoundaryField(boundary);
  }
  Foam::label internalSize() const override;
  Foam::label boundarySize(const std::string & boundary) const override;
  std::vector<std::string> boundaryNames() const override { return _accessor->boundaryNames(); };
  void evaluateInternal(const std::vector<Point> & points) const override;
  void evaluateBoundary(const std::string & boundary,
                        const std::vector<Point> & points) const override;

private:
  std::unique_ptr<LibMeshTransferEvaluator<T>> _evaluator;
  FoamFieldAccessor<T> * _accessor;
};

extern template class LibMeshToFoamTransfer<Foam::scalar>;
extern template class LibMeshToFoamTransfer<Foam::vector>;
