/*
 * License: CeCILL-C
 *
 * Copyright (c) 2026 Ludovic Andrieux
 * contributor(s): Ludovic Andrieux (2026)
 *
 * ludovic.andrieux23@gmail.com
 *
 * This software is a header-only C++ interpolation library provided as a
 * single header file. It offers templated interpolators for generic value
 * types (e.g. double, Vector2, Vector3, Eigen::VectorXd) and implements
 * several interpolation methods such as Linear, Hermite and Catmull-Rom.
 *
 * This software is governed by the CeCILL-C license under French law and
 * abiding by the rules of distribution of free software. You can use,
 * modify and/or redistribute the software under the terms of the CeCILL-C
 * license as circulated by CEA, CNRS and INRIA at the following URL:
 * https://www.cecill.info
 *
 * This software is distributed WITHOUT ANY WARRANTY; without even the
 * implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
 */

#pragma once

#include "interpolation/numerics.hpp"
#include "interpolation/interval_search.hpp"
#include "interpolation/core.hpp"
#include "interpolation/interp1d.hpp"
#include "interpolation/tensor.hpp"
#include "interpolation/interpnd.hpp"
#include "interpolation/interp2d.hpp"
#include "interpolation/interp3d.hpp"

#undef INTERPOLATION_DETAIL_ZONE

// EOF
