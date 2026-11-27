#include "fvCFD_moose.h"
#include "MultiApplibMeshToFoamTransfer.h"
#include "FoamProblem.h"
#include "LibMeshShapeFunctionEvaluator.h"
#include "LibMeshNearestLocationEvaluator.h"
#include "MooseEnum.h"
#include "MooseError.h"
#include "MultiApp.h"
#include "Registry.h"
#include "MooseVariableFieldBase.h"
#include <memory>
#include <set>

registerMooseObject("hippoApp", MultiApplibMeshToFoamTransfer);

InputParameters
MultiApplibMeshToFoamTransfer::validParams()
{
  InputParameters params = MultiAppFoamTransfer::validParams();
  params.addParam<std::vector<std::string>>(
      "foam_boundaries",
      std::vector<std::string>{},
      "Destination patches. If omitted, use all boundaries exposed by the receiving accessor. "
      "An explicitly empty list transfers no boundary values.");
  params.addParam<bool>(
      "volume", false, "Transfer values at cell centres into the receiving internal field.");
  params.addRequiredParam<VariableName>(
      "foam_variable", "Registered destination object name (variable, BC, or other field owner)");
  params.addRequiredParam<VariableName>(
      "libmesh_variable",
      "Source libMesh scalar or vector field, which determines the destination type");
  params.addParam<MooseEnum>("evaluation_method",
                             MooseEnum("shape_function nearest_location", "shape_function"),
                             "Source field evaluation method.");
  params.addParam<MooseEnum>(
      "source_type",
      MooseEnum("nodes centroids variable_default", "variable_default"),
      "Sampling for nearest_location: nodes, centroids (vertex averages), or "
      "variable_default (nodes for nodal variables, centroids otherwise). "
      "Source geometry and destination mappings are cached and must remain fixed.");
  params.addRangeCheckedParam<unsigned int>(
      "num_nearest_points",
      1,
      "num_nearest_points > 0",
      "Number of globally nearest samples to average equally. Distance ties are resolved by "
      "global entity ID, independently of source rank ownership.");
  return params;
}

MultiApplibMeshToFoamTransfer::MultiApplibMeshToFoamTransfer(const InputParameters & params)
  : MultiAppFoamTransfer(params),
    _foam_var_name(getParam<VariableName>("foam_variable")),
    _libmesh_var_name(getParam<VariableName>("libmesh_variable"))
{
  if (getParam<MooseEnum>("evaluation_method") != "nearest_location" &&
      isParamSetByUser("source_type"))
    paramError("source_type", "Only valid with evaluation_method = nearest_location.");
  if (getParam<MooseEnum>("evaluation_method") != "nearest_location" &&
      isParamSetByUser("num_nearest_points"))
    paramError("num_nearest_points", "Only valid with evaluation_method = nearest_location.");
}

void
MultiApplibMeshToFoamTransfer::validateVolumeDestination()
{
  if (!getParam<bool>("volume"))
    return;

  bool missing_internal = false;
  bool size_mismatch = false;

  // Check local storage only on parent ranks hosting the child.
  if (_transfer->hasAccessor())
  {
    missing_internal = !_transfer->hasInternalField();
    if (!missing_internal)
      size_mismatch =
          _transfer->internalSize() != foamProblem(getActiveToProblem()).mesh().fvMesh().nCells();
  }

  // Ranks without a child must report the same failure before entering evaluation collectives.
  comm().max(missing_internal);
  if (missing_internal)
    paramError("volume", "Receiving accessor '", _foam_var_name, "' has no internal field.");

  comm().max(size_mismatch);
  if (size_mismatch)
    paramError("volume",
               "Destination internal field size must match the local OpenFOAM cell count.");
}

Point
MultiApplibMeshToFoamTransfer::mapFoamPointToSourceFrame(const Foam::vector & point) const
{
  Point point_in_target_frame;
  for (unsigned int d = 0; d < Foam::vector::nComponents; ++d)
    point_in_target_frame(d) = point[d];
  return mapPointToActiveSourceFrame(point_in_target_frame);
}

void
MultiApplibMeshToFoamTransfer::buildTransferMapping()
{
  _boundary_points.clear();
  _volume_points.clear();

  // Collect destination points on parent ranks hosting the Hippo child.
  if (_transfer->hasAccessor())
  {
    auto & foam_problem = foamProblem(getActiveToProblem());
    const auto & mesh = foam_problem.mesh().fvMesh();
    const auto & patches = mesh.boundary();

    // Use cell centres as the volume points to be passed to libMesh
    if (getParam<bool>("volume"))
    {
      const auto & centres = mesh.C().primitiveField();
      _volume_points.reserve(centres.size());
      for (const auto & point : centres)
        _volume_points.push_back(mapFoamPointToSourceFrame(point));
    }

    std::vector<std::string> foam_boundaries;
    if (isParamSetByUser("foam_boundaries"))
      foam_boundaries = getParam<std::vector<std::string>>("foam_boundaries");
    else
      foam_boundaries = _transfer->boundaryNames();

    for (const auto & boundary : foam_boundaries)
    {
      if (_boundary_points.find(boundary) != _boundary_points.end())
        mooseError("Patch '", boundary, "' is specified more than once.");

      const auto patch_id = patches.findIndex(boundary);
      if (patch_id < 0)
        mooseError("Unknown OpenFOAM patch '", boundary, "'.");

      const auto & patch = patches[patch_id];
      if (patch.size() != _transfer->boundarySize(boundary))
        mooseError("Destination field size does not match OpenFOAM patch '", boundary, "'.");

      // Store boundary face centres in patch field order.
      auto & points = _boundary_points[boundary];
      points.reserve(patch.size());

      for (const auto & point : patch.Cf())
        points.push_back(mapFoamPointToSourceFrame(point));
    }
  }

  if (isParamSetByUser("foam_boundaries"))
    _boundaries = getParam<std::vector<std::string>>("foam_boundaries");
  else
  {
    // OpenFOAM physical patches normally exist on every child rank, even with zero faces.
    // Parent ranks without the child still need their names for collective evaluation.
    // The union gives all parent ranks the same order and also permits rank-dependent
    // boundary selections in partial accessors.
    std::set<std::string> boundaries;
    for (const auto & entry : _boundary_points)
      boundaries.insert(entry.first);
    comm().set_union(boundaries);
    _boundaries.assign(boundaries.begin(), boundaries.end());
  }
  _mapping_built = true;
}

void
MultiApplibMeshToFoamTransfer::transferValues()
{
  const std::vector<Point> empty_points;
  if (getParam<bool>("volume"))
    _transfer->evaluateInternal(_volume_points);
  for (const auto & boundary : _boundaries)
  {
    const auto local = _boundary_points.find(boundary);
    const auto & points = local != _boundary_points.end() ? local->second : empty_points;
    // Every source rank participates, including ranks without this destination patch.
    _transfer->evaluateBoundary(boundary, points);
  }
}

void
MultiApplibMeshToFoamTransfer::execute()
{
  getAppInfo();

  if (_current_direction != TO_MULTIAPP)
    mooseError("MultiApplibMeshToFoamTransfer currently supports only parent-to-child transfers.");

  auto multi_app = getToMultiApp();
  if (multi_app->numGlobalApps() != 1)
    paramError("to_multi_app",
               "MultiApplibMeshToFoamTransfer requires exactly one child instance in the selected "
               "MultiApp; received ",
               multi_app->numGlobalApps(),
               ".");

  setActiveFromProblem(multi_app->problemBase(), 0);
  const bool has_destination = multi_app->hasLocalApp(0);
  if (has_destination)
    setActiveToProblem(multi_app->appProblemBase(0), 0);

  if (!_mapping_built)
  {
    const auto & source = getActiveFromProblem().getVariable(
        0, _libmesh_var_name, Moose::VarKindType::VAR_ANY, Moose::VarFieldType::VAR_FIELD_ANY);
    if (source.fieldType() == Moose::VarFieldType::VAR_FIELD_VECTOR)
      initializeTransfer<Foam::vector>(has_destination);
    else if (source.fieldType() == Moose::VarFieldType::VAR_FIELD_STANDARD)
      initializeTransfer<Foam::scalar>(has_destination);
    else
      paramError("libmesh_variable", "Transfers support scalar and vector fields only.");

    validateVolumeDestination();
    buildTransferMapping();
  }

  transferValues();
}

template <typename T>
void
MultiApplibMeshToFoamTransfer::initializeTransfer(bool has_destination)
{
  LibMeshSourceField<T> source(getActiveFromProblem(), _libmesh_var_name);
  std::unique_ptr<LibMeshTransferEvaluator<T>> evaluator;
  if (getParam<MooseEnum>("evaluation_method") == "nearest_location")
    evaluator = std::make_unique<LibMeshNearestLocationEvaluator<T>>(
        source,
        getActiveFromProblem(),
        _displaced_source_mesh,
        comm(),
        getParam<MooseEnum>("source_type"),
        getParam<unsigned int>("num_nearest_points"));
  else
    evaluator = std::make_unique<LibMeshShapeFunctionEvaluator<T>>(
        source, getActiveFromProblem(), _displaced_source_mesh, comm());

  auto * accessor = has_destination
                        ? &foamProblem(getActiveToProblem()).getFieldAccessor<T>(_foam_var_name)
                        : nullptr;
  _transfer = std::make_unique<LibMeshToFoamTransfer<T>>(std::move(evaluator), accessor);
}
