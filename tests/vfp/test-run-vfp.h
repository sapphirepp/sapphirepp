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
 * @file tests/vfp/test-run-vfp.h
 * @author Florian Schulze (florian.schulze@mpi-hd.mpg.de)
 * @brief Implement functions for vfp test runs.
 */

#ifndef TESTS_TESTRUNVFP_H
#define TESTS_TESTRUNVFP_H

#include <deal.II/base/function.h>
#include <deal.II/base/mpi.h>
#include <deal.II/base/parameter_handler.h>

#include <deal.II/numerics/data_out.h>

#include <mpi.h>

#include <fstream>
#include <iostream>

#include "output-parameters.h"
#include "sapphirepp-logstream.h"
#include "vfp-parameters.h"
#include "vfp-solver.h"



/**
 * @brief Output solution and exact solution for the VFP test run.
 *
 * @tparam dim Dimension of the reduced phase space \f$ (\mathbf{x}, p) \f$,
 *         `dim_ps`
 * @param vfp_solver @ref sapphirepp::VFP::VFPSolver
 * @param vfp_parameters Parameters for the VFP equation
 * @param output_parameters Parameters for the output
 * @param exact_solution Exact solution to compare to
 * @param filename Overwrite for the @ref base_file_name
 */
template <unsigned int dim>
void
test_run_vfp_output(const sapphirepp::VFP::VFPSolver<dim>     &vfp_solver,
                    const sapphirepp::VFP::VFPParameters<dim> &vfp_parameters,
                    sapphirepp::Utils::OutputParameters &output_parameters,
                    const dealii::Function<dim>         &exact_solution,
                    const std::string                   &filename = "")
{
  using namespace sapphirepp;
  using namespace VFP;

  // dealii::TimerOutput::Scope timer_section(vfp_solver.get_timer(),
  //                                          "VFP - Output");
  dealii::LogStream::Prefix prefix("Output", saplog);
  saplog << "Output results at t = " << vfp_solver.get_current_time()
         << std::endl;
  dealii::DataOut<dim> data_out;
  data_out.attach_dof_handler(vfp_solver.get_dof_handler());

  AssertDimension(exact_solution.n_components,
                  vfp_solver.get_pde_system().system_size);
  dealii::PETScWrappers::MPI::Vector exact_solution_vector;
  exact_solution_vector.reinit(
    vfp_solver.get_dof_handler().locally_owned_dofs(), MPI_COMM_WORLD);

  const std::string function_symbol =
    ((vfp_flags & VFPFlags::scaled_distribution_function) != VFPFlags::none) ?
      "g" :
      "f";

  // Output numeric solution
  data_out.add_data_vector(vfp_solver.get_current_solution(),
                           PDESystem::create_component_name_list(
                             vfp_solver.get_pde_system().system_size,
                             "numeric_" + function_symbol + "_"));

  // Output projected exact solution (skip in steady-state)
  if ((vfp_flags & VFPFlags::time_evolution) != VFPFlags::none)
    {
      vfp_solver.project(exact_solution, exact_solution_vector);
      data_out.add_data_vector(exact_solution_vector,
                               PDESystem::create_component_name_list(
                                 vfp_solver.get_pde_system().system_size,
                                 "project_" + function_symbol + "_"));
    }

  // Output interpolated exact solution
  dealii::VectorTools::interpolate(vfp_solver.get_dof_handler(),
                                   exact_solution,
                                   exact_solution_vector);
  data_out.add_data_vector(exact_solution_vector,
                           PDESystem::create_component_name_list(
                             vfp_solver.get_pde_system().system_size,
                             "interpol_" + function_symbol + "_"));

  // Output the partition of the mesh
  const auto           &triangulation = vfp_solver.get_triangulation();
  dealii::Vector<float> subdomain(triangulation.n_active_cells());
  for (unsigned int i = 0; i < subdomain.size(); ++i)
    subdomain(i) = static_cast<float>(triangulation.locally_owned_subdomain());
  data_out.add_data_vector(subdomain, "subdomain");

  // if (output_parameters.debug_input_functions)
  //   {
  //     // Add input functions
  //     dealii::PETScWrappers::MPI::Vector temp(
  //       debug_input_functions_dof_handler.locally_owned_dofs(),
  //       mpi_communicator);
  //     dealii::VectorTools::interpolate(debug_input_functions_dof_handler,
  //                                      debug_input_functions,
  //                                      temp);
  //     data_out.add_data_vector(
  //       debug_input_functions_dof_handler,
  //       temp,
  //       debug_input_functions.create_component_name_list());
  //   }

  data_out.build_patches(vfp_parameters.polynomial_degree);
  output_parameters.write_results<dim>(
    data_out,
    vfp_solver.get_current_time_step_number(),
    vfp_solver.get_current_time(),
    true,
    filename);

  // probe_location.probe_all_points(
  //   dof_handler,
  //   mapping,
  //   locally_relevant_current_solution,
  //   vfp_solver.get_current_time_step_number(),
  //   vfp_solver.get_current_time(),
  //   function_symbol);
}



/**
 * @brief Calculate the L2 error for the VFP test run.
 *
 * @tparam dim Dimension of the reduced phase space \f$ (\mathbf{x}, p) \f$,
 *         `dim_ps`
 * @param vfp_solver @ref sapphirepp::VFP::VFPSolver
 * @param exact_solution Exact solution to compare to
 * @param error_file Output stream to save the error
 * @param max_L2_error Maximum expected L2 error.
 *        Do not compare for `max_L2_error = 0`.
 * @param weight Weights for the error
 */
template <unsigned int dim>
void
test_run_vfp_error(const sapphirepp::VFP::VFPSolver<dim> &vfp_solver,
                   dealii::Function<dim>                 &exact_solution,
                   dealii::ConditionalOStream            &error_file,
                   const double                           max_L2_error = 0.,
                   const dealii::Function<dim, double>   *weight = nullptr)
{
  using namespace sapphirepp;

  // dealii::TimerOutput::Scope timer_section(vfp_solver.get_timer(),
  //                                          "VFP - Error");
  dealii::LogStream::Prefix prefix_error("Error", saplog);
  saplog << "Calculate L2 error" << std::endl;
  const double L2_error =
    vfp_solver.compute_global_error(exact_solution,
                                    dealii::VectorTools::L2_norm,
                                    dealii::VectorTools::L2_norm,
                                    weight);
  const double L2_norm =
    vfp_solver.compute_weighted_norm(dealii::VectorTools::L2_norm,
                                     dealii::VectorTools::L2_norm,
                                     weight);
  saplog << "L2_error = " << L2_error << ", L2_norm = " << L2_norm
         << ", rel error = " << L2_error / L2_norm << std::endl;

  saplog << "Calculate L1 error" << std::endl;
  const double L1_error =
    vfp_solver.compute_global_error(exact_solution,
                                    dealii::VectorTools::L1_norm,
                                    dealii::VectorTools::L1_norm,
                                    weight);
  const double L1_norm =
    vfp_solver.compute_weighted_norm(dealii::VectorTools::L1_norm,
                                     dealii::VectorTools::L1_norm,
                                     weight);
  saplog << "L1_error = " << L1_error << ", L1_norm = " << L1_norm
         << ", rel error = " << L1_error / L1_norm << std::endl;

  saplog << "Calculate Linfty error" << std::endl;
  const double Linfty_error =
    vfp_solver.compute_global_error(exact_solution,
                                    dealii::VectorTools::Linfty_norm,
                                    dealii::VectorTools::Linfty_norm,
                                    weight);
  const double Linfty_norm =
    vfp_solver.compute_weighted_norm(dealii::VectorTools::Linfty_norm,
                                     dealii::VectorTools::Linfty_norm,
                                     weight);
  saplog << "Linfty_error = " << Linfty_error
         << ", Linfty_norm = " << Linfty_norm
         << ", rel error = " << Linfty_error / Linfty_norm << std::endl;

  error_file << vfp_solver.get_current_time_step_number() << "," //
             << vfp_solver.get_current_time() << ","             //
             << L2_norm << ","                                   //
             << L2_error << ","                                  //
             << L2_error / L2_norm << ","                        //
             << L1_norm << ","                                   //
             << L1_error << ","                                  //
             << L1_error / L1_norm << ","                        //
             << Linfty_norm << ","                               //
             << Linfty_error << ","                              //
             << Linfty_error / Linfty_norm << std::endl;

  if (max_L2_error > 0.)
    AssertThrow((L2_error / L2_norm) < max_L2_error,
                dealii::ExcMessage(
                  "L2 error is too large! (" +
                  dealii::Utilities::to_string(L2_error / L2_norm) + " > " +
                  dealii::Utilities::to_string(max_L2_error) + ")"));
}



/**
 * @brief Test run for the VFP module.
 *
 * @tparam dim Dimension of the reduced phase space \f$ (\mathbf{x}, p) \f$,
 *         `dim_ps`
 * @param vfp_parameters Parameters for the VFP equation
 * @param physical_parameters User defined parameters of the problem
 * @param output_parameters Parameters for the output
 * @param exact_solution Exact solution to compare to
 * @param max_L2_error Maximum expected L2 error.
 *        Do not compare for `max_L2_error = 0`.
 * @param weight Weights for the error
 * @param compare_each_time_step Compare against `max_L2_error` each time step?
 * @return Returns `0` on success,
 *         or `1` if an error or exception occurred during the test run.
 */
template <unsigned int dim>
int
test_run_vfp(const sapphirepp::VFP::VFPParameters<dim> &vfp_parameters,
             const sapphirepp::PhysicalParameters      &physical_parameters,
             sapphirepp::Utils::OutputParameters       &output_parameters,
             dealii::Function<dim>                     &exact_solution,
             const double                               max_L2_error = 0.,
             const dealii::Function<dim, double>       *weight       = nullptr,
             const bool compare_each_time_step                       = true)
{
  sapphirepp::saplog << "Start test run VFP" << std::endl;
  try
    {
      using namespace sapphirepp;
      using namespace VFP;
      dealii::LogStream::Prefix prefix_test("VFPTest", saplog);

      if constexpr ((vfp_flags & VFPFlags::time_evolution) == VFPFlags::none)
        AssertThrow(false, dealii::ExcNotImplemented());

      /** [Create error file] */
      const unsigned int mpi_rank =
        dealii::Utilities::MPI::this_mpi_process(MPI_COMM_WORLD);
      std::ofstream error_ofstream;
      if (mpi_rank == 0)
        {
          error_ofstream.open(output_parameters.output_path / "error.csv");
          AssertThrow(!error_ofstream.fail(),
                      dealii::ExcFileNotOpen(output_parameters.output_path /
                                             "error.csv"));
        }
      dealii::ConditionalOStream error_file(error_ofstream, mpi_rank == 0);

      error_file << "time_step_number" << ","  //
                 << "time" << ","              //
                 << "L2_norm" << ","           //
                 << "L2_error" << ","          //
                 << "relative_L2_error" << "," //
                 << "L1_norm" << ","           //
                 << "L1_error" << ","          //
                 << "relative_L1_error" << "," //
                 << "Linfty_norm" << ","       //
                 << "Linfty_error" << ","      //
                 << "relative_Linfty_error" << std::endl;
      /** [Create error file] */


      /** [Setup vfp_solver] */
      VFPSolver<dim> vfp_solver(vfp_parameters,
                                physical_parameters,
                                output_parameters);
      vfp_solver.setup();
      /** [Setup vfp_solver] */


      /** [Time loop] */
      double next_output_time = 0.;
      while ((vfp_parameters.final_time - vfp_solver.get_current_time()) >
             vfp_parameters.min_time_step)
        {
          exact_solution.set_time(vfp_solver.get_current_time());
          /** [Time loop] */


          /** [Output solution] */
          if (vfp_solver.get_current_time() >= next_output_time)
            {
              test_run_vfp_output<dim>(vfp_solver,
                                       vfp_parameters,
                                       output_parameters,
                                       exact_solution);
              next_output_time += output_parameters.output_time_step;
              if ((output_parameters.output_time_step > 0.) &&
                  (next_output_time < vfp_solver.get_current_time()))
                {
                  saplog.print_warning(
                    "Simulation time step larger than output time step. "
                    "Skipping intermediate time steps!");
                  next_output_time =
                    (std::floor(vfp_solver.get_current_time() /
                                output_parameters.output_time_step) +
                     1) *
                    output_parameters.output_time_step;
                }
              /** [Output solution] */


              /** [Calculate error] */
              test_run_vfp_error<dim>(vfp_solver,
                                      exact_solution,
                                      error_file,
                                      compare_each_time_step ? max_L2_error :
                                                               0.,
                                      weight);
            }
          /** [Calculate error] */


          /** [Time step] */
          const double max_time_step =
            std::min(vfp_parameters.final_time - vfp_solver.get_current_time(),
                     vfp_parameters.max_time_step);
          vfp_solver.do_time_step(max_time_step);
        }
      /** [Time step] */


      /** [Last time step] */
      exact_solution.set_time(vfp_solver.get_current_time());

      test_run_vfp_output<dim>(vfp_solver,
                               vfp_parameters,
                               output_parameters,
                               exact_solution);

      test_run_vfp_error<dim>(
        vfp_solver, exact_solution, error_file, max_L2_error, weight);
      /** [Last time step] */


      /** [End simulation] */
      if (mpi_rank == 0)
        error_ofstream.close();

      saplog << "Simulation ended at t = " << vfp_solver.get_current_time()
             << " \t[" << dealii::Utilities::System::get_time() << "]"
             << std::endl;

      {
        dealii::LogStream::Prefix prefix("Summary", saplog);
        saplog << "START PERFORMANCE SUMMARY" << std::endl;
        dealii::Utilities::System::MemoryStats memory_stats;
        dealii::Utilities::System::get_memory_stats(memory_stats);
        saplog << "Peak (local) resident memory size (HWM):    \t" //
               << memory_stats.VmHWM << " KiB"                     //
               << " \t= " << (memory_stats.VmHWM >> 10) << " MiB " //
               << " \t= " << (memory_stats.VmHWM >> 20) << " GiB " //
               << std::endl;
        saplog << "Peak (local) virtual/available memory size: \t"  //
               << memory_stats.VmPeak << " KiB"                     //
               << " \t= " << (memory_stats.VmPeak >> 10) << " MiB " //
               << " \t= " << (memory_stats.VmPeak >> 20) << " GiB " //
               << std::endl;

        vfp_solver.get_timer().print_wall_time_statistics(MPI_COMM_WORLD, 0.1);
        vfp_solver.get_timer().print_summary();
        saplog << "END PERFORMANCE SUMMARY" << std::endl;
      }
      /** [End simulation] */
    }
  catch (std::exception &exc)
    {
      sapphirepp::saplog.print_error(exc);
      return 1;
    }
  catch (...)
    {
      std::cerr << std::endl;
      std::cerr << "\n"
                << "----------------------------------------------------"
                << "\n"
                << "Unknown exception!" << "\n"
                << "Aborting!" << "\n"
                << "----------------------------------------------------"
                << std::endl;
      return 1;
    }

  sapphirepp::saplog << "Succeeded test run VFP." << std::endl;
  return 0;
}



/**
 * @brief Compare the solution after the VFP solver finished.
 *
 * @tparam dim Dimension of the reduced phase space \f$ (\mathbf{x}, p) \f$,
 *         `dim_ps`
 * @param vfp_solver @ref sapphirepp::VFP::VFPSolver.
 *                    Must already have finished `run()`.
 * @param vfp_parameters Parameters for the VFP equation
 * @param physical_parameters User defined parameters of the problem
 * @param output_parameters Parameters for the output
 * @param exact_solution Exact solution to compare to
 * @param max_L2_error Maximum expected L2 error.
 *        Do not compare for `max_L2_error = 0`.
 * @param weight Weights for the error
 * @return Returns `0` on success, or `1` if an error or exception occurs.
 */
template <unsigned int dim>
int
test_run_compare_final(
  const sapphirepp::VFP::VFPSolver<dim>                 &vfp_solver,
  const sapphirepp::VFP::VFPParameters<dim>             &vfp_parameters,
  [[maybe_unused]] const sapphirepp::PhysicalParameters &physical_parameters,
  sapphirepp::Utils::OutputParameters                   &output_parameters,
  dealii::Function<dim>                                 &exact_solution,
  const double                                           max_L2_error = 0.,
  const dealii::Function<dim, double>                   *weight       = nullptr)
{
  sapphirepp::saplog << "Compare to exact solution" << std::endl;
  try
    {
      using namespace sapphirepp;
      using namespace VFP;
      dealii::LogStream::Prefix prefix_test("VFPTest", saplog);

      /** [Create error file] */
      const unsigned int mpi_rank =
        dealii::Utilities::MPI::this_mpi_process(MPI_COMM_WORLD);
      std::ofstream error_ofstream;
      if (mpi_rank == 0)
        {
          error_ofstream.open(output_parameters.output_path / "error.csv");
          AssertThrow(!error_ofstream.fail(),
                      dealii::ExcFileNotOpen(output_parameters.output_path /
                                             "error.csv"));
        }
      dealii::ConditionalOStream error_file(error_ofstream, mpi_rank == 0);

      error_file << "time_step_number" << ","  //
                 << "time" << ","              //
                 << "L2_norm" << ","           //
                 << "L2_error" << ","          //
                 << "relative_L2_error" << "," //
                 << "L1_norm" << ","           //
                 << "L1_error" << ","          //
                 << "relative_L1_error" << "," //
                 << "Linfty_norm" << ","       //
                 << "Linfty_error" << ","      //
                 << "relative_Linfty_error" << std::endl;
      /** [Create error file] */


      /** [Compare to exact solution] */
      exact_solution.set_time(vfp_solver.get_current_time());

      test_run_vfp_output<dim>(vfp_solver,
                               vfp_parameters,
                               output_parameters,
                               exact_solution,
                               "exact_solution");

      test_run_vfp_error<dim>(
        vfp_solver, exact_solution, error_file, max_L2_error, weight);

      if (mpi_rank == 0)
        error_ofstream.close();
      /** [Compare to exact solution] */
    }
  catch (std::exception &exc)
    {
      sapphirepp::saplog.print_error(exc);
      return 1;
    }
  catch (...)
    {
      std::cerr << std::endl;
      std::cerr << "\n"
                << "----------------------------------------------------"
                << "\n"
                << "Unknown exception!" << "\n"
                << "Aborting!" << "\n"
                << "----------------------------------------------------"
                << std::endl;
      return 1;
    }

  sapphirepp::saplog << "Succeeded test run VFP." << std::endl;
  return 0;
}

#endif
