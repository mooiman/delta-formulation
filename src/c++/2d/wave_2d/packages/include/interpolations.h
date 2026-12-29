//
// Programmer: Jan Mooiman
// Copyright (C) 2025 Jan Mooiman
// SPDX-License-Identifier: GPL-3.0-or-later
//
// Interpolation and geometric helper declarations used by the finite-volume
// discretization.
//

#ifndef INTERPOLATIONS_H
#define INTERPOLATIONS_H

#include <cstddef>
#include <vector>

// Cell-centre and sub-control-volume-face interpolation.
double c_scv(double c0, double c1, double c2, double c3);
double scvf_xi(double c0, double c1, double c2, double c3);
double scvf_eta(double c0, double c1, double c2, double c3);

// Derivatives at cell centres and sub-control-volume faces.
double dcdx_scv(double c0, double c1, double c2, double c3);
double dcdy_scv(double c0, double c1, double c2, double c3);
double dcdx_scvf_n(double c0, double c1, double c2, double c3);
double dcdx_scvf_t(double c0, double c1, double c2, double c3);
double dcdy_scvf_n(double c0, double c1, double c2, double c3);
double dcdy_scvf_t(double c0, double c1, double c2, double c3);

// Geometry helpers. Vector arguments remain non-const here to preserve
// compatibility with the corresponding implementation declarations.
double polygon_area(std::vector<double>& x, std::vector<double>& y);
std::vector<double> scv_areas(
    std::vector<double>& x,
    std::vector<double>& y,
    std::size_t& p_0,
    std::size_t& ny);

std::vector<double> cv_nodes(double x0, double x1, double x2, double x3);
std::vector<double> scv_nodes(int scv_i, double x0, double x1, double x2, double x3);

#endif // INTERPOLATIONS_H
