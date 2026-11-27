#pragma once

#include "InputParameters.h"
#include "MultiAppFoamTransfer.h"
#include "LibMeshToFoamTransfer.h"
#include <map>
#include <memory>
#include <string>
#include <vector>

class MultiApplibMeshToFoamTransfer : public MultiAppFoamTransfer
{
public:
  static InputParameters validParams();

  MultiApplibMeshToFoamTransfer(const InputParameters & params);

  void execute() override;

private:
  template <typename T>
  void initializeTransfer(bool has_destination);
  void validateVolumeDestination();
  void buildTransferMapping();
  /// Convert an OpenFOAM destination point and map it into the active source frame.
  Point mapFoamPointToSourceFrame(const Foam::vector & point) const;
  void transferValues();

  std::unique_ptr<LibMeshToFoamTransferBase> _transfer;
  /// Registered destination object name
  const VariableName & _foam_var_name;
  /// Source libMesh variable name
  const VariableName & _libmesh_var_name;
  std::map<std::string, std::vector<Point>> _boundary_points;
  /// Source-frame cell centres in local OpenFOAM cell order.
  std::vector<Point> _volume_points;

  /// Common evaluation order on all parent ranks, including ranks without the child.
  std::vector<std::string> _boundaries;

  bool _mapping_built{false};
};
