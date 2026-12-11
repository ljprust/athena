//========================================================================================
// Athena++ astrophysical MHD code
// Copyright(C) 2014 James M. Stone <jmstone@princeton.edu> and other code contributors
// Licensed under the 3-clause BSD License, see LICENSE file for details
//========================================================================================
//! \file transonic.cpp
//! \brief Initializes parallel flow in one direction in both cylindrical and
//! spherical polar coordinates.

// C headers

// C++ headers
#include <algorithm>  // min
#include <cmath>      // sqrt
#include <cstdlib>    // srand
#include <cstring>    // strcmp()
#include <fstream>
#include <iostream>   // endl
#include <limits>
#include <sstream>    // stringstream
#include <stdexcept>  // runtime_error
#include <string>     // c_str()

// Athena++ headers
#include "../athena.hpp"
#include "../athena_arrays.hpp"
#include "../bvals/bvals.hpp"
#include "../coordinates/coordinates.hpp"
#include "../eos/eos.hpp"
#include "../field/field.hpp"
#include "../globals.hpp"
#include "../hydro/hydro.hpp"
#include "../mesh/mesh.hpp"
#include "../orbital_advection/orbital_advection.hpp"
#include "../parameter_input.hpp"

#if MAGNETIC_FIELDS_ENABLED
#error "This problem generator does not support magnetic fields"
#endif

// inflow/outflow BCs
void WindTunnel2DOuterX1(MeshBlock *pmb, Coordinates *pco, AthenaArray<Real> &prim, FaceField &b,
                       Real time, Real dt,
                       int il, int iu, int jl, int ju, int kl, int ku, int ngh);
// vacuum boundary
void WindTunnel2DInnerX1(MeshBlock *pmb, Coordinates *pco, AthenaArray<Real> &prim, FaceField &b,
                       Real time, Real dt,
                       int il, int iu, int jl, int ju, int kl, int ku, int ngh);

namespace {
// problem parameters which are useful to make global to this file
Real rho0, vel0, p0, gammagas, mu, RAR;
bool diode;
} // namespace

//========================================================================================
//! \fn void Mesh::InitUserMeshData(ParameterInput *pin)
//! \brief Function to initialize problem-specific data in mesh class.  Can also be used
//! to initialize variables which are global to (and therefore can be passed to) other
//! functions in this file.  Called in Mesh constructor.
//========================================================================================

void Mesh::InitUserMeshData(ParameterInput *pin) {
  // Get parameters for gravitatonal potential of central point mass
  rho0     = pin->GetOrAddReal("problem","rho0",1.0);
  p0       = pin->GetOrAddReal("problem","p0",1.0);
  gammagas = pin->GetOrAddReal("hydro","gamma",0.0);
  diode    = pin->GetOrAddBoolean("problem","diode",false);
  EnrollUserBoundaryFunction(BoundaryFace::outer_x1, WindTunnel2DOuterX1);

  Real mu, mach, cs;

  cs = std::sqrt(gammagas*p0/rho0);
  mu = pin->GetOrAddReal("problem","machangle",0.0);
  if (mu>8.0) { // subsonic
    mach = 1.0/std::sqrt(std::cos(mu*3.14159/16.0)*std::cos(mu*3.14159/16.0)+1.0);
  } else { // supersonic
    mach = 1.0/std::sin(mu*3.14159/16.0);
  }
  vel0 = mach*cs;
  std::cout << "Detected Mach number: " << mach << std::endl;

  return;
}

void MeshBlock::InitUserMeshBlockData(ParameterInput *pin)
{
  AllocateUserOutputVariables(4);
  return;
}

void MeshBlock::UserWorkBeforeOutput(ParameterInput *pin)
{
  for(int k=ks; k<=ke; k++) {
    for(int j=js; j<=je; j++) {
      for(int i=is; i<=ie; i++) {
        user_out_var(0,k,j,i) = pcoord->fluxDivX1(k,j,i);
        user_out_var(1,k,j,i) = pcoord->vDotGradRho(0,k,j,i);
        user_out_var(2,k,j,i) = pcoord->vDotGradRho(1,k,j,i);
        user_out_var(3,k,j,i) = pcoord->vDotGradRho(2,k,j,i);
      }
    }
  }
}

//========================================================================================
//! \fn void MeshBlock::ProblemGenerator(ParameterInput *pin)
//! \brief Initializes wind tunnel.
//========================================================================================

void MeshBlock::ProblemGenerator(ParameterInput *pin) {
  Real x2;

  //  Initialize density and momenta
  for (int k=ks; k<=ke; ++k) {
    for (int j=js; j<=je; ++j) {
      x2 = pcoord->x2v(j);
      for (int i=is; i<=ie; ++i) {

        if (std::strcmp(COORDINATE_SYSTEM, "cylindrical") == 0) {
          phydro->u(IM1,k,j,i) =  rho0*vel0*std::cos(x2); // radial
          phydro->u(IM2,k,j,i) = -rho0*vel0*std::sin(x2); // azimuth
          phydro->u(IM3,k,j,i) =  0.0;               // z
        } else if (std::strcmp(COORDINATE_SYSTEM, "spherical_polar") == 0) {
          phydro->u(IM1,k,j,i) =  rho0*vel0*std::cos(x2); // radial
          phydro->u(IM2,k,j,i) = -rho0*vel0*std::sin(x2); // polar
          phydro->u(IM3,k,j,i) =  0.0;               // azimuth
        } else {
          std::stringstream msg;
          msg << "### FATAL ERROR in transonic.cpp ProblemGenerator" << std::endl
              << "no acceptable coord system found" << std::endl;
          ATHENA_ERROR(msg);
        }

        phydro->u(IDN,k,j,i) = rho0;
        phydro->u(IEN,k,j,i) = p0/(gammagas-1.0) + 0.5*rho0*vel0*vel0;
      }
    }
  }

  return;
}

//----------------------------------------------------------------------------------------
//! \fn void WindTunnel2DOuterX1()
//  \brief Sets boundary condition on upstream boundary (oib) for wind tunnel
//
// Quantities at this boundary are held fixed at the constant upstream state

void WindTunnel2DOuterX1(MeshBlock *pmb, Coordinates *pco, AthenaArray<Real> &prim, FaceField &b,
                  Real time, Real dt,
                  int il, int iu, int jl, int ju, int kl, int ku, int ngh) {

  bool inflow, applyDiode;
  Real x2;

  for (int k=kl; k<=ku; ++k) {
    for (int j=jl; j<=ju; ++j) {
      for (int i=1;  i<=ngh; ++i) {
        x2=pco->x2v(j);
        inflow = x2 > 3.14159/2.0;

        if (inflow) {
          // set half of the outer boundary to upstream conditions
          prim(IDN,k,j,iu+i) =  rho0;
          prim(IM1,k,j,iu+i) =  vel0*std::cos(x2); // radial
          prim(IM2,k,j,iu+i) = -vel0*std::sin(x2); // azimuth
          prim(IM3,k,j,iu+i) =  0.0;               // z
          prim(IEN,k,j,iu+i) =  p0;
        } else {
          // the other half lets gas outflow freely
          prim(IDN,k,j,iu+i) = prim(IDN,k,j,iu);
          prim(IM2,k,j,iu+i) = prim(IM2,k,j,iu);
          prim(IM3,k,j,iu+i) = prim(IM3,k,j,iu);
          prim(IEN,k,j,iu+i) = prim(IEN,k,j,iu);

          // ensure that no gas enters through the outflow boundary
          // by giving the radial velocity some TLC
          applyDiode = prim(IM1,k,j,iu) < 0.0;
          if (diode && applyDiode) {
            prim(IM1,k,j,iu+i) = 0.0;
          } else {
            prim(IM1,k,j,iu+i) = prim(IM1,k,j,iu);
          }
        }

      }
    }
  }
}
