#include "LibMeshToFoamTransfer.h"
#include "FoamProblem.h"
#include "MooseAppCoordTransform.h"
#include "MooseError.h"
#include <set>
#include <utility>

template <typename T>
LibMeshToFoamTransfer<T>::LibMeshToFoamTransfer(
    std::unique_ptr<LibMeshTransferEvaluator<T>> evaluator,
    std::optional<std::reference_wrapper<FoamProblem>> local_destination,
    const libMesh::Parallel::Communicator & communicator,
    std::string field_name,
    bool volume,
    std::optional<std::vector<std::string>> boundaries)
  : _evaluator(std::move(evaluator)),
    _local_destination(local_destination),
    _communicator(communicator),
    _field_name(std::move(field_name)),
    _volume(volume),
    _boundaries(std::move(boundaries))
{
}

template <typename T>
void
LibMeshToFoamTransfer<T>::validateVolumeDestination() const
{
  if (!_volume || !_accessor)
    return;

  auto & accessor = _accessor->get();
  if (!accessor.hasInternalField())
    mooseError("volume: Receiving accessor '", _field_name, "' has no internal field.");

  if (accessor.internalField().size() != _local_destination->get().mesh().fvMesh().nCells())
    mooseError("volume: Destination internal field size must match the local OpenFOAM cell count.");
}

template <typename T>
void
LibMeshToFoamTransfer<T>::initialSetup(const MultiAppCoordTransform & source_transform,
                                       const MultiAppCoordTransform & destination_transform)
{
  // Only child-hosting ranks have destination storage to validate.
  if (_local_destination)
    _accessor = std::ref(_local_destination->get().getFieldAccessor<T>(_field_name));
  validateVolumeDestination();

  // Reset the cached destination mapping.
  _volume_points.clear();
  _boundary_points.clear();

  std::vector<std::string> local_boundaries;
  if (_accessor)
  {
    // Validate the requested patches, defaulting to all boundaries exposed by the accessor.
    local_boundaries = _boundaries ? *_boundaries : _accessor->get().boundaryNames();
    const auto & patches = _local_destination->get().mesh().fvMesh().boundary();
    std::set<std::string> seen;
    for (const auto & boundary : local_boundaries)
    {
      const auto patch_id = patches.findIndex(boundary);
      if (!seen.insert(boundary).second)
        mooseError("foam_boundaries: Patch '", boundary, "' is specified more than once.");

      if (patch_id < 0)
        mooseError("foam_boundaries: Unknown OpenFOAM patch '", boundary, "'.");

      // An accessor may not have a boundary that is present in OpenFOAM
      if (!_accessor->get().hasBoundaryField(boundary))
        mooseError("foam_boundaries: Receiving accessor '",
                   _field_name,
                   "' has no boundary field '",
                   boundary,
                   "'.");

      if (patches[patch_id].size() != _accessor->get().boundaryField(boundary).size())
        mooseError("foam_boundaries: Destination field size does not match OpenFOAM patch '",
                   boundary,
                   "'.");
    }
  }

  if (_accessor)
  {
    // Map destination coordinates through the common frame into the source frame.
    const auto map_point = [&](const Foam::vector & point)
    {
      Point target_point;
      for (unsigned int d = 0; d < Foam::vector::nComponents; ++d)
        target_point(d) = point[d];
      return source_transform.mapBack(destination_transform(target_point));
    };
    const auto & mesh = _local_destination->get().mesh().fvMesh();

    // Cache cell and face centres in the same order as their destination field entries.
    if (_volume)
    {
      const auto & centres = mesh.C().primitiveField();
      _volume_points.reserve(centres.size());
      for (const auto & point : centres)
        _volume_points.push_back(map_point(point));
    }

    for (const auto & boundary : local_boundaries)
    {
      const auto & patch = mesh.boundary()[mesh.boundary().findIndex(boundary)];
      auto & points = _boundary_points[boundary];
      points.reserve(patch.size());
      for (const auto & point : patch.Cf())
        points.push_back(map_point(point));
    }
  }

  // Every parent rank must evaluate boundaries in the same order.
  if (!_boundaries)
  {
    // Child ranks normally share patch names, even where a patch has no local faces.
    // Parent ranks without the child have no accessor or local boundary names, but must
    // participate in every boundary evaluation. The union gives all parent ranks the same
    // list and also accommodates different boundary selections in partial accessors.
    std::set<std::string> boundaries(local_boundaries.begin(), local_boundaries.end());
    _communicator.set_union(boundaries);
    _boundaries.emplace(boundaries.begin(), boundaries.end());
  }
}

template <typename T>
void
LibMeshToFoamTransfer<T>::execute() const
{
  Foam::Field<T> empty_field;
  const std::vector<Point> empty_points;
  if (_volume)
  {
    // Ranks without the child still participate with empty volume points and storage.
    auto & field = _accessor ? _accessor->get().internalField() : empty_field;
    _evaluator->evaluate(_volume_points, field);
  }
  for (const auto & boundary : *_boundaries)
  {
    // Ranks without the child or this accessor boundary participate with empty points and storage.
    const auto local = _boundary_points.find(boundary);
    const auto & points = local != _boundary_points.end() ? local->second : empty_points;
    auto & field = _accessor && _accessor->get().hasBoundaryField(boundary)
                       ? _accessor->get().boundaryField(boundary)
                       : empty_field;
    _evaluator->evaluate(points, field);
  }
}

template class LibMeshToFoamTransfer<Foam::scalar>;
template class LibMeshToFoamTransfer<Foam::vector>;
