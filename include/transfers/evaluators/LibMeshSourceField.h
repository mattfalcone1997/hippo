#pragma once

#include "MooseTypes.h"
#include "fvCFD_moose.h"

class FEProblemBase;
class MooseVariableFieldBase;
namespace libMesh
{
class System;
class MeshBase;
class Elem;
class Node;
}

/// Borrow a libMesh source variable and reconstruct typed values, without searches or communication.
template <typename T>
class LibMeshSourceField
{
public:
  LibMeshSourceField(libMesh::System & system, unsigned int variable);
  LibMeshSourceField(FEProblemBase & problem, const VariableName & variable);

  libMesh::System & system() const { return _system; }
  unsigned int variable() const { return _variable; }
  libMesh::MeshBase & mesh() const;
  bool isNodal() const;

  /// Read a Lagrange node's components from the current local solution.
  T nodalValue(const libMesh::Node & node) const;
  /// Evaluate the FE field on the supplied geometry, using matching source entity IDs and DOFs.
  T elementValue(const libMesh::Elem & geometry, const Point & point) const;

private:
  explicit LibMeshSourceField(MooseVariableFieldBase & source);
  libMesh::System & _system;
  const unsigned int _variable;
};

template <>
Foam::scalar LibMeshSourceField<Foam::scalar>::elementValue(const libMesh::Elem & geometry,
                                                            const Point & point) const;
template <>
Foam::vector LibMeshSourceField<Foam::vector>::elementValue(const libMesh::Elem & geometry,
                                                            const Point & point) const;

extern template class LibMeshSourceField<Foam::scalar>;
extern template class LibMeshSourceField<Foam::vector>;
