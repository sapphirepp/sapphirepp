// -----------------------------------------------------------------------------
//
// Copyright (C) 2023 by the Sapphire++ authors
//
// This file is part of Sapphire++.
//
// Sapphire++ is free software: you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License as published by the Free
// Software Foundation, either version 3 of the License, or (at your option) any
// later version.
//
// Sapphire++ is distributed in the hope that it will be useful, but WITHOUT ANY
// WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR
// A PARTICULAR PURPOSE. See the GNU Lesser General Public License for more
// details.
//
// You should have received a copy of the GNU Lesser General Public License
// along with Sapphire++. If not, see <https://www.gnu.org/licenses/>.
//
// -----------------------------------------------------------------------------

/**
 * @file vfp-solver.h
 * @author Nils Schween (nils.schween@mpi-hd.mpg.de)
 * @author Florian Schulze (florian.schulze@mpi-hd.mpg.de)
 * @brief Define @ref sapphirepp::VFP::VFPSolver
 */

#ifndef VFP_VFPSOLVER_H
#define VFP_VFPSOLVER_H

#include <deal.II/base/conditional_ostream.h>
#include <deal.II/base/exceptions.h>
#include <deal.II/base/function.h>
#include <deal.II/base/index_set.h>
#include <deal.II/base/mpi.h>
#include <deal.II/base/quadrature.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/tensor_function.h>
#include <deal.II/base/timer.h>
#include <deal.II/base/types.h>
#include <deal.II/base/utilities.h>

#include <deal.II/distributed/shared_tria.h>
#include <deal.II/distributed/tria.h>

#include <deal.II/dofs/dof_handler.h>

#include <deal.II/fe/fe_dgq.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/mapping_q1.h>

#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/lapack_full_matrix.h>
#include <deal.II/lac/petsc_sparse_matrix.h>
#include <deal.II/lac/petsc_vector.h>
#include <deal.II/lac/sparsity_pattern.h>

#include <deal.II/numerics/vector_tools.h>

#include <mpi.h>

#include <sstream>
#include <type_traits>

#include "config.h"
#include "debug-input-functions.h"
#include "numerical-flux.h"
#include "output-parameters.h"
#include "pde-system.h"
#include "probe-location.h"
#include "vfp-flags.h"
#include "vfp-parameters.h"



namespace sapphirepp
{
  namespace VFP
  {
    using namespace dealii;



    /**
     * @brief This class solves the Vlasov-Fokker-Planck equation
     *
     * Solve the Vlasov-Fokker-Planck equation specified with by the @ref
     * VFPFlags. We distinguish between two different dimensions of the problem:
     *
     *  - The dimension of the \f$ (\mathbf{x}) \f$-space, called configuration
     *    space (`dim_cs`). Depending on the setup, this can be 1, 2 or 3.
     *  - The total dimension of the problem in the reduced phase space \f$
     *    (\mathbf{x}, p) \f$, `dim_ps`. In the momentum depended case this
     *    equals `dim_ps = dim_cs + 1`, in the momentum independent
     *    (transport-only) case `dim_ps = dim_cs`.
     *
     * Since we decompose the \f$ \mathbf{p} \f$ momentum part into spherical
     * harmonics, we always solve for the full 3 dimensions in momentum space.
     *
     * Note that `dim_ps` equals the dimension of the numerical problem, i.e.
     * the grid and solution are of dimension `dim_ps`.
     *
     * @note Due to limitations of @dealii, the total dimension of the problem
     *       must be smaller or equal to 3, `dim_ps <= 3`.
     *
     *
     * @tparam dim Dimension of the reduced phase space \f$ (\mathbf{x}, p) \f$,
     *         `dim_ps`
     */
    template <unsigned int dim>
    class VFPSolver
    {
    public:
      /**
       * Type of triangulation.
       *
       * @note `parallel::distributed:Triangulation` does not allow 1D. To
       *       maintain the possibility to compute 1D scenarios, we replace it
       *       with `parallel::shared::Triangulation`.
       */
      using Triangulation =
        typename std::conditional_t<dim != 1,
                                    parallel::distributed::Triangulation<dim>,
                                    parallel::shared::Triangulation<dim>>;

      /** Is the momentum term activated? */
      static constexpr bool momentum =
        (vfp_flags & VFPFlags::momentum) != VFPFlags::none ? true : false;
      /** Dimension in reduced phase space */
      static constexpr int dim_ps = dim;
      /** Dimension of the configuration space */
      static constexpr int dim_cs = dim - momentum;
      /** Do we use a logarithmic momentum variable? */
      static constexpr bool logarithmic_p =
        (vfp_flags & VFPFlags::linear_p) == VFPFlags::none;



      /**
       * @brief Constructor
       *
       * Constructs the VFP solver with the given parameters. It does not setup
       * the system yet. This is done in the @ref setup() method.
       *
       * @param vfp_parameters Parameters for the VFP equation
       * @param physical_parameters User defined parameters of the problem
       * @param output_parameters Parameters for the output
       */
      VFPSolver(const VFPParameters<dim_ps>   &vfp_parameters,
                const PhysicalParameters      &physical_parameters,
                const Utils::OutputParameters &output_parameters);



      /** @{ */
      /**
       * @brief Setup the VFP solver
       *
       * This methods must be called before any other function. It sets up the
       * grid, the dof_handler, the linear system, and the inital conditions.
       */
      void
      setup();

      /**
       * @brief Solve the VFP equation
       *
       * This method solves the VFP equation with the parameters given in the
       * constructor. It is the main method of this class.
       *
       * @param resume Resume simulation from checkpoint?
       */
      void
      run(const bool resume = false);
      /** @} */


      /**
       * @brief Steady state solver for the VFP equation
       *
       * Solve the the linear system resulting from the weak formulation
       * if not time derivative of the distribution function is present.
       */
      void
      steady_state_solve();


      /**
       * @brief Perform one time step and advance current time and time step.
       *
       * @param max_time_step Maximum time step
       * @return double time_step_size used
       */
      double
      do_time_step(const double max_time_step);



      /**
       * @brief Output the results
       *
       * @note This function should be a const member, but HDF5 output requires
       *       non-const
       */
      void
      output_results();



      /** @{ */
      /**
       * @brief Write and read the (meta) data of this object from a archive.
       *
       * Write and read the data of this object from a stream
       * for the purpose of serialization using the BOOST serialization library.
       * Note that this does not serialize the grid
       * and thus does not write/read full checkpoints!
       * For that refer to the @ref checkpoint() and @ref restart() methods.
       *
       * @tparam Archive BOOST input/outout archive.
       * @param ar Archive.
       * @param version Archive version.
       */
      template <class Archive>
      void
      serialize(Archive &ar, const unsigned int version);

      /**
       * @brief Create and save a checkpoint.
       *
       * The simulation can be resumed from a checkpoint
       * using the @ref restart() method.
       *
       * @see @ref resume-parallel-shock
       */
      void
      checkpoint();

      /**
       * @brief Resume the simulation from a checkpoint.
       *
       * Note, that the checkpoint must use the same dimension,
       * @ref VFPFlags and Finite Elements.
       * Other parameters can be changed on your own risk.
       *
       * @see @ref resume-parallel-shock
       */
      void
      restart();
      /** @} */



      /**
       * @name Utility functions
       * @{
       */
      /**
       * @brief Project a function onto the finite element space
       *
       * Note that this function can only be called **after** the setup in
       * @ref setup().
       *
       * @param f Function to project
       * @param projected_function Vector returning the projected functions
       */
      void
      project(const Function<dim>        &f,
              PETScWrappers::MPI::Vector &projected_function) const;


      /**
       * @brief Compute the total global error of the solution with respect to
       *        the exact solution
       *
       * The total global error is computed as
       *
       * \f[
       *    d = \lVert \mathbf{d}_K \rVert_X
       * \f]
       *
       * with the global norm \f$ X \f$ and the cell-wise error
       *
       * \f[
       *    \mathbf{d}_K = \lVert \mathbf{u} - \mathbf{u_h} \rVert_Y
       * \f]
       *
       * where \f$ Y \f$ is the cell-wise norm, \f$ u \f$ denotes the exact
       * solution and \f$ u_h \f$ numerical approximation.
       *
       * Note that this function can only be called **after** @ref setup().
       *
       * For more details see
       * @dealref{VectorTools::integrate_difference,namespaceVectorTools,aec4da3324bbce54d7c12dd54c59dd915}
       * and
       * @dealref{VectorTools::compute_global_error,namespaceVectorTools,a21eb62d70953182dcc2b15c4e14dd533}.
       *
       * @param exact_solution Exact/comparison solution of the VFP equation
       *        \f$ u \f$
       * @param cell_norm Cell-wise norm \f$ Y \f$
       * @param global_norm Global norm \f$ X \f$
       * @param weight The additional argument weight allows to evaluate
       *        weighted norms. For details see
       *        @dealref{VectorTools::integrate_difference,namespaceVectorTools,aec4da3324bbce54d7c12dd54c59dd915}.
       * @return The total global error \f$ d \f$
       */
      double
      compute_global_error(
        const Function<dim_ps>         &exact_solution,
        const VectorTools::NormType    &cell_norm,
        const VectorTools::NormType    &global_norm,
        const Function<dim_ps, double> *weight = nullptr) const;

      /**
       * @brief Compute the (weighted) norm of the solution
       *
       * Note that this function can only be called **after** @ref setup().
       *
       * For more details see
       * @ref compute_global_error(),
       * @dealref{VectorTools::integrate_difference,namespaceVectorTools,aec4da3324bbce54d7c12dd54c59dd915}
       * and
       * @dealref{VectorTools::compute_global_error,namespaceVectorTools,a21eb62d70953182dcc2b15c4e14dd533}.
       *
       * @param cell_norm Cell-wise norm
       * @param global_norm Global norm
       * @param weight The additional argument weight allows to evaluate
       *        weighted norms. For details see
       *        @dealref{VectorTools::integrate_difference,namespaceVectorTools,aec4da3324bbce54d7c12dd54c59dd915}.
       * @return The weighted norm of the solution
       */
      double
      compute_weighted_norm(
        const VectorTools::NormType    &cell_norm,
        const VectorTools::NormType    &global_norm,
        const Function<dim_ps, double> *weight = nullptr) const;
      /** @} */



      /**
       * @name Accessors
       * @{
       */
      /**
       * @brief Get the PDE system object
       *
       * @return const PDESystem&
       */
      const PDESystem &
      get_pde_system() const;

      /**
       * @brief Get the triangulation object
       *
       * @return const Triangulation&
       */
      const Triangulation &
      get_triangulation() const;

      /**
       * @brief Get the dof handler object
       *
       * @return const DoFHandler<dim>&
       */
      const DoFHandler<dim> &
      get_dof_handler() const;

      /**
       * @brief Get the current (locally relevant) solution
       *
       * @return const PETScWrappers::MPI::Vector&
       */
      const PETScWrappers::MPI::Vector &
      get_current_solution() const;

      /**
       * @brief Get the current time.
       *
       * @return double
       */
      double
      get_current_time() const;

      /**
       * @brief Get the current time step number.
       *
       * @return unsigned int
       */
      unsigned int
      get_current_time_step_number() const;

      /**
       * @brief Get the timer object
       *
       * @return const TimerOutput&
       */
      const TimerOutput &
      get_timer() const;
      /** @} */



    private:
      /** @{ */
      /** VFP parameter */
      const VFPParameters<dim_ps> vfp_parameters;
      /** User defined parameter */
      const PhysicalParameters physical_parameters;
      /**
       * Output parameter
       *
       * @note The object should be constant, but HDF5 output requires non-const
       */
      Utils::OutputParameters output_parameters;
      /** @} */

      /** @{ */
      /** @ref PDESystem */
      PDESystem pde_system;
      /** @} */

      /** @ref NumericalFlux */
      NumericalFlux<dim_ps, momentum, logarithmic_p> numerical_flux; // todo

      /** MPI communicator */
      const MPI_Comm mpi_communicator;

      /** @dealref{Triangulation}, i.e. Grid for the problem */
      Triangulation triangulation;

      /** @{ */
      /** @dealref{DoFHandler} */
      DoFHandler<dim_ps> dof_handler;

      /** Set of locally owned dofs */
      IndexSet locally_owned_dofs;
      /** Set of locally relevant  dofs */
      IndexSet locally_relevant_dofs;
      /** @}  */

      /**
       * @dealref{Mapping}
       *
       * @note The explicit use of a mapping is most likely related to the usage
       *       of mesh_loop as well
       */
      const MappingQ1<dim_ps> mapping;

      /** @dealref{FESystem} */
      const FESystem<dim_ps> fe;

      /** @{ */
      /**
       * Cell quadrature
       *
       * @note Quadratures are members of this class (and not e.g. part of the
       *       assemble_system method), because I am using the mesh_loop
       * function
       */
      const QGauss<dim_ps> quadrature;
      /** Face quadrature */
      const QGauss<dim_ps - 1> quadrature_face;
      /** @} */

      /**
       * @brief @dealref{AffineConstraints}
       *
       * The constraints object is used for the @ref
       * distribute_local_to_global() function
       */
      const AffineConstraints<double> constraints;

      /** @{ */
      /** @dealref{SparsityPattern} */
      SparsityPattern sparsity_pattern;
      /** Mass matrix */
      PETScWrappers::MPI::SparseMatrix mass_matrix;
      /** DG matrix */
      PETScWrappers::MPI::SparseMatrix dg_matrix;
      /** System matrix, depends on time stepping method */
      PETScWrappers::MPI::SparseMatrix system_matrix;
      /** Source */
      PETScWrappers::MPI::Vector locally_owned_current_source;
      /** Non-homogeneous boundary conditions */
      PETScWrappers::MPI::Vector locally_owned_current_bc;
      /** System right hand side, depends on time stepping method */
      PETScWrappers::MPI::Vector system_rhs;
      /** @} */

      /** @{ */
      /** Previous solution */
      PETScWrappers::MPI::Vector locally_owned_previous_solution;
      /** Current solution */
      PETScWrappers::MPI::Vector locally_relevant_current_solution;
      /** @} */

      /** @{ */
      /** Current time. */
      double current_time;
      /** Current time step numer. */
      unsigned int current_time_step_number;
      /** @} */

      /** @{ */
      /** Global maximum CFL time step. */
      double global_dt_cfl;
      /** Global maximum CFL time step in x-direction. */
      double global_dt_cfl_cs;
      /** Global maximum CFL time step in p-direction. */
      double global_dt_cfl_p;
      /** @} */

      /** @{ */
      /** Postprocessor to probe points in phase space */
      ProbeLocation<dim_ps> probe_location;
      /** @} */

      /** The exponent \f$ s \f$ of \f$ p^{s}\f$ used to rescale the
          distribution function as \f$ p^{s} f\f$ */
      const double scaling_spectral_index;

      /** Sign changes used for reflective boundary conditions
          (y-z-plane, i.e. lower/upper x) */
      std::array<std::vector<double>, 3> reflective_bc_signature;

      /** @{ */
      /** Scattering frequency \f$ \nu \f$  */
      ScatteringFrequency<dim_ps> scattering_frequency;
      /** Source term \f$ S \f$ */
      Source<dim_ps> source_function;
      /** Magnetic field \f$ \mathbf{B} \f$ */
      MagneticField<dim_ps> magnetic_field;
      /** Background velocity field \f$ \mathbf{u} \f$ */
      BackgroundVelocityField<dim_ps> background_velocity_field;

      /** Boundary values for inflow boundaries */
      BoundaryValueFunction<dim_ps> bc_value_function;
      /** @} */

      /** @{ */
      /** Debug output for input functions */
      DebugInputFunctions<dim_ps> debug_input_functions;

      /** @dealref{DoFHandler} for @ref DebugInputFunctions */
      DoFHandler<dim_ps> debug_input_functions_dof_handler;
      /** @} */

      /** @{ */
      /**
       * Output stream for timer output
       *
       * @note Should only be used for TimerOutput
       */
      ConditionalOStream pcout;
      /** @dealref{TimerOutput} */
      TimerOutput timer;
      /** Did the mesh change since the last output? */
      bool output_write_mesh;
      /** @} */



      /** @{ */
      /**
       * @brief Creates the grid
       *
       * Setup @ref triangulation
       */
      void
      make_grid();

      /**
       * @brief Creates a mesh resolving a shock in x-direction
       *
       * Create a mesh with a shock at x = 0. Around the shock the mesh is
       * equidistant with a constant step size \f$ \Delta x_s \f$ . Outside the
       * shock region the step size increases with a scaling \f$ r \f$ of the
       * step size:
       *
       * \f[
       *    \Delta x_i = r^i \cdot \Delta x_s
       * \f]
       *
       * The grid in all other directions is equidistant. The corner points are
       * given by `p1` and `p2`. The number of cells in x-direction is
       * determined, so that the gird at includes `p1[0]` and `p2[0]`.
       */
      void
      make_shock_grid();

      /**
       * @brief Setup data structure for the linear system
       *
       * Setup the @ref dof_handler
       */
      void
      setup_system();
      /** @} */



      /** @{ */
      /**
       * @brief Assemble the DG matrix
       *
       * Compute the @ref dg_matrix
       *
       * @param time Time of the current time step
       * @param compute_cfl Compute @ref global_dt_cfl
       */
      void
      assemble_dg_matrix(const double time, const bool compute_cfl);
      /** @} */



      /**
       * @name Time stepping methods
       * @{
       */
      /**
       * @brief Calculate one time step with the theta method
       *
       * @param time Current time
       * @param max_time_step Time step size
       * @return double time_step_size used
       */
      double
      theta_method(const double time, const double max_time_step);

      /**
       * @brief Calculate one time step with the fourth order explicit
       *        Runge-Kutta method
       *
       * @param time Current time
       * @param max_time_step Time step size
       * @return double time_step_size used
       */
      double
      explicit_runge_kutta(const double time, const double max_time_step);

      /**
       * @brief Calculate one time step with the low-storage explicit
       *        Runge-Kutta method. See p. 64 in @cite Hesthaven_NodalDG
       *	for details.
       *
       * @todo Do not reassemble the DG matrix in the first stage of the ERK
       *
       * @param time Current time
       * @param max_time_step Time step size
       * @return double time_step_size used
       */
      double
      low_storage_explicit_runge_kutta(const double time,
                                       const double max_time_step);
      /** @} */
    };

  } // namespace VFP
} // namespace sapphirepp



// ---------------------- inline and template functions --------------------


template <unsigned int dim>
inline double
sapphirepp::VFP::VFPSolver<dim>::do_time_step(const double max_time_step)
{
  saplog << "Time step " << std::setw(6) << std::right
         << current_time_step_number << " at t = " << current_time << " \t["
         << Utilities::System::get_time() << "]" << std::endl;

  double time_step_size = 0.;

  switch (vfp_parameters.time_stepping_method)
    {
      case TimeSteppingMethod::forward_euler:
      case TimeSteppingMethod::backward_euler:
      case TimeSteppingMethod::crank_nicolson:
        time_step_size = theta_method(current_time, max_time_step);
        break;
      case TimeSteppingMethod::erk4:
        time_step_size = explicit_runge_kutta(current_time, max_time_step);
        break;
      case TimeSteppingMethod::lserk4:
        time_step_size =
          low_storage_explicit_runge_kutta(current_time, max_time_step);
        break;
      default:
        AssertThrow(false, ExcNotImplemented());
    }

  current_time += time_step_size;
  current_time_step_number += 1;
  return time_step_size;
}



template <unsigned int dim>
template <class Archive>
inline void
sapphirepp::VFP::VFPSolver<dim>::serialize(
  Archive                            &ar,
  [[maybe_unused]] const unsigned int version)
{
  // Check if dim, vfp_flags and FESystem are the same to ensure consistency
  unsigned int saved_dim   = dim;
  unsigned int saved_flags = static_cast<unsigned int>(vfp_flags);
  std::string  saved_fe    = fe.get_name();
  ar & saved_dim;
  ar & saved_flags;
  ar & saved_fe;
  AssertThrow(saved_dim == dim,
              ExcMessage("Dimension of saved archive does not match: " +
                         Utilities::to_string(saved_dim) +
                         " != " + Utilities::to_string(dim)));
  std::stringstream error_message;
  error_message << "VFPFlags of saved archive do not match!\n"            //
                << "Saved " << static_cast<VFPFlags>(saved_flags) << "\n" //
                << "Active " << vfp_flags;
  AssertThrow(saved_flags == static_cast<unsigned int>(vfp_flags),
              ExcMessage(error_message.str()));
  AssertThrow(saved_fe == fe.get_name(),
              ExcMessage("FESystem of saved archive do not match: " + saved_fe +
                         " != " + fe.get_name()));

  ar & current_time;
  ar & current_time_step_number;
  ar & output_parameters;
}



template <unsigned int dim>
inline const sapphirepp::VFP::PDESystem &
sapphirepp::VFP::VFPSolver<dim>::get_pde_system() const
{
  return pde_system;
}



template <unsigned int dim>
inline const typename sapphirepp::VFP::VFPSolver<dim>::Triangulation &
sapphirepp::VFP::VFPSolver<dim>::get_triangulation() const
{
  return triangulation;
}



template <unsigned int dim>
inline const dealii::DoFHandler<dim> &
sapphirepp::VFP::VFPSolver<dim>::get_dof_handler() const
{
  return dof_handler;
}



template <unsigned int dim>
inline const dealii::PETScWrappers::MPI::Vector &
sapphirepp::VFP::VFPSolver<dim>::get_current_solution() const
{
  return locally_relevant_current_solution;
}



template <unsigned int dim>
inline double
sapphirepp::VFP::VFPSolver<dim>::get_current_time() const
{
  return current_time;
}



template <unsigned int dim>
inline unsigned int
sapphirepp::VFP::VFPSolver<dim>::get_current_time_step_number() const
{
  return current_time_step_number;
}



template <unsigned int dim>
inline const dealii::TimerOutput &
sapphirepp::VFP::VFPSolver<dim>::get_timer() const
{
  return timer;
}



#include "vfp-solver.template.h"

#endif
