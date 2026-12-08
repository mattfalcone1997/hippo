#pragma once

#include "pTraits.H"
#include "libmesh/id_types.h"
#include "libmesh/libmesh_common.h"
#include "timpi/standard_type.h"

#include "FoamParallelTypes.h"

template <typename T>
struct Evaluation
{
  /// Sum of the source values represented by this evaluation.
  T value = Foam::pTraits<T>::zero;
  /// Number of source values in the sum.
  unsigned int count = 0;
  libMesh::Real distance_squared = 0.;
  libMesh::dof_id_type entity_id = 0;
};

namespace TIMPI
{

/// pull_parallel_vector_data needs an MPI datatype to send Evaluation<T> responses directly.
/// This specialization combines the datatype for T with those for the evaluation metadata.
template <typename T>
class StandardType<Evaluation<T>> : public DataType
{
public:
  static constexpr bool is_fixed_type = true;

  explicit StandardType([[maybe_unused]] const Evaluation<T> * example = nullptr)
  {
#ifdef TIMPI_HAVE_MPI
    Evaluation<T> temporary;
    const auto & contribution = example ? *example : temporary;

    StandardType<T> value_type(&contribution.value);
    StandardType<unsigned int> count_type;
    StandardType<libMesh::Real> distance_type;
    StandardType<libMesh::dof_id_type> entity_type;

    MPI_Aint base;
    MPI_Aint offsets[4];

    timpi_call_mpi(MPI_Get_address(&contribution, &base));

    timpi_call_mpi(MPI_Get_address(&contribution.value, &offsets[0]));

    timpi_call_mpi(MPI_Get_address(&contribution.count, &offsets[1]));

    timpi_call_mpi(MPI_Get_address(&contribution.distance_squared, &offsets[2]));

    timpi_call_mpi(MPI_Get_address(&contribution.entity_id, &offsets[3]));

    for (auto & offset : offsets)
      offset -= base;

    int lengths[4] = {1, 1, 1, 1};

    MPI_Datatype types[4] = {value_type, count_type, distance_type, entity_type};

    MPI_Datatype prototype;

    timpi_call_mpi(MPI_Type_create_struct(4, lengths, offsets, types, &prototype));

    timpi_call_mpi(MPI_Type_create_resized(prototype, 0, sizeof(Evaluation<T>), &_datatype));

    this->commit();

    timpi_call_mpi(MPI_Type_free(&prototype));
#endif
  }

  /// Duplicate the MPI datatype so each instance can free its own handle.
  StandardType([[maybe_unused]] const StandardType & other) : DataType()
  {
#ifdef TIMPI_HAVE_MPI
    timpi_call_mpi(MPI_Type_dup(other._datatype, &_datatype));
#endif
  }

  // Assignment must not shallow-copy an owned MPI datatype handle.
  StandardType & operator=(const StandardType &) = delete;

  ~StandardType() { this->free(); }
};

} // namespace TIMPI
