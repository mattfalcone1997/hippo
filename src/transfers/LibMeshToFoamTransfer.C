#include "LibMeshToFoamTransfer.h"
#include "MooseError.h"
#include <utility>

template <typename T>
LibMeshToFoamTransfer<T>::LibMeshToFoamTransfer(
    std::unique_ptr<LibMeshTransferEvaluator<T>> evaluator, FoamFieldAccessor<T> * accessor)
  : _evaluator(std::move(evaluator)), _accessor(accessor)
{
}

template <typename T>
bool
LibMeshToFoamTransfer<T>::hasInternalField() const
{
  return _accessor->hasInternalField();
}

template <typename T>
Foam::label
LibMeshToFoamTransfer<T>::internalSize() const
{
  if (!_accessor->hasInternalField())
    mooseError("Foam field does not have internal field");

  return _accessor->internalField().size();
}

template <typename T>
Foam::label
LibMeshToFoamTransfer<T>::boundarySize(const std::string & boundary) const
{
  return _accessor->boundaryField(boundary).size();
}

template <typename T>
void
LibMeshToFoamTransfer<T>::evaluateInternal(const std::vector<Point> & points) const
{
  Foam::Field<T> empty;
  auto & destination = _accessor ? _accessor->internalField() : empty;
  _evaluator->evaluate(points, destination);
}

template <typename T>
void
LibMeshToFoamTransfer<T>::evaluateBoundary(const std::string & boundary,
                                           const std::vector<Point> & points) const
{
  // Partial accessors can expose different patches on different child ranks.
  Foam::Field<T> empty;
  auto & destination = hasBoundaryField(boundary) ? _accessor->boundaryField(boundary) : empty;
  _evaluator->evaluate(points, destination);
}

template class LibMeshToFoamTransfer<Foam::scalar>;
template class LibMeshToFoamTransfer<Foam::vector>;
