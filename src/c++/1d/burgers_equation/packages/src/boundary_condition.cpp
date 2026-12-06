//---------------------------------------------------------------
// Programmer: Jan Mooiman
// Email     : jan.mooiman@outlook.com
//
//    Solving the 1D Burgers equation, fully implicit with delta-formulation and Modified Newton iteration 
//    Copyright (C) 2026 Jan Mooiman
//
//    This program is free software: you can redistribute it and/or modify
//    it under the terms of the GNU General Public License as published by
//    the Free Software Foundation, either version 3 of the License, or
//    (at your option) any later version.
//
//    This program is distributed in the hope that it will be useful,
//    but WITHOUT ANY WARRANTY; without even the implied warranty of
//    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//    GNU General Public License for more details.
//
//    You should have received a copy of the GNU General Public License
//    along with this program.  If not, see <https://www.gnu.org/licenses/>.
//
//------------------------------------------------------------------------------
//   DESCRIPTION
//
//   Boundary conditions for the 1D Burgers equation
//

#include "boundary_condition.h"

void boundary_condition(double& bc0_out, double& bc0_in, double& time, double& treg, std::string bc_signal, double u_initial, struct _data_input input_data)
{
    double reg_factor = 1.0;
    if (time < treg)
    {
        double ttmp = time/treg;
         //reg_factor = 3.0 * ttmp * ttmp - 2.0 * ttmp * ttmp * ttmp;  // cubic interpolation
        reg_factor = std::exp(-1. / ttmp) / (std::exp(-1. / ttmp) + std::exp(-1. / (1. - ttmp)));  // smoothstep function   
    }

    if (bc_signal == "constant" ||
        bc_signal == "periodic" )
    {
        //
        // Given value at both sides
        //
        bc0_out = u_initial + reg_factor * (bc0_in - u_initial);
    }
    else if (bc_signal == "sine")
    {
        //
        // given sine function at left boundary
        //
        if (time < treg)
        {
            double reg_a = 0.0;
            double reg_b = 1.0;
            double reg_interp = 0.0;

            double ttmp = time/treg;
            reg_factor = 0.5 * (-std::cos(M_PI * ttmp) + 1.0);
            reg_interp = reg_a + (reg_b - reg_a) * reg_factor;  // 0 <= reg_factor <= 1
            bc0_out = u_initial + reg_interp;
        }
        else
        {
            bc0_out =  u_initial + ( -std::cos(M_PI * time / treg) );
        }
    }
    else if (bc_signal == "colombo")
    {
        //
        // constant value at left boundary, dependent on the location of x_begin (assumed to be zero)
        //
        if (time < treg)
        {
            bc0_out = u_initial + reg_factor * std::exp(input_data.physics.src_alpha * bc0_in);
        }
        else
        {
            bc0_out =  u_initial + std::exp(input_data.physics.src_alpha * bc0_in);
        }
    }
    else
    {
        std::cout << "----------------------------" << std::endl;
        std::cout << "Boundary signal \"" << bc_signal << "\" not supported" << std::endl;
        std::cout << "Press Enter to finish";
        std::cin.ignore();
        exit(1);
    }
}
