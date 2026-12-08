// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#ifndef EQ_ASSEM_H 
#define EQ_ASSEM_H 

#include "ComMod.h"
#include "SolutionStates.h"
#include "Simulation.h"

namespace eq_assem {

void b_assem_neu_bc(ComMod& com_mod, const faceType& lFa, const Vector<double>& hg, const SolutionStates& solutions);

void b_neu_folw_p(ComMod& com_mod, const bcType& lBc, const faceType& lFa, const Vector<double>& hg, const SolutionStates& solutions);

/// @brief Assemble the energy-consistent base condition on the face lFa
/// (ustruct, 3D): the traction -h |J F^{-T} N| v(x), with h interpolated
/// from the nodal values hg (-p w) and v(x) = v0 + b x (x - xbar) from vb =
/// [v0, b, xbar] (set_bc_neu).
void b_neu_ecb(ComMod& com_mod, const faceType& lFa, const Vector<double>& hg, const Vector<double>& vb,
    const SolutionStates& solutions);

/// @brief Integrals over the face lFa (3D), in the intermediate configuration
/// of the generalized-alpha method and with the quadrature of b_neu_folw_p(),
/// with m = J F^{-T} N (N the outward unit normal in the reference
/// configuration), dmu = wg |m| dA (wg interpolated from nodal values) and x
/// the current position: entries 0-2 int m dA (the area vector of the
/// deformed face), 3 int dmu, 4-6 int x x m dA, 7-9 int x dmu, 10-15 int x_i
/// x_j dmu for ij = 00, 11, 22, 01, 12, 20. Summed over all processes.
Vector<double> ecb_face_integrals(ComMod& com_mod, const CmMod& cm_mod, const faceType& lFa,
    const Vector<double>& wg, const SolutionStates& solutions);

/// @brief Update the vectors that the linear solver uses for the tangent
/// contribution of a resistance or coupled boundary condition, so that they
/// follow the deformed geometry under a follower pressure load.
///
/// Computes the integral over the face of N_a * n for each node a, where N_a
/// is the shape function of the node and n is the normal (see Brown et al.
/// 2024, Eq. 56), and stores it in the linear solver face
/// com_mod.lhs.face[lBc.lsPtr] twice:
/// - as unit_pressure_load, in the intermediate configuration of the
///   generalized-alpha method, where the residual of the follower pressure
///   load is assembled;
/// - as flowrate_derivative, in the configuration at the end of the time
///   step: it is the derivative of the flow rate with respect to the nodal
///   velocities.
///
/// The flow rate of a struct equation coupled to svZeroD or is integrated on
/// the deformed face, so it also depends on the nodal displacements. Its
/// derivative with respect to them, with the velocity held fixed, is added to
/// flowrate_derivative multiplied by beta*dt/gamma: the ratio between the
/// changes of displacement and velocity that an increment of the unknown
/// produces. This is currently not supported for ustruct or svOneD (struct
/// cannot currently be coupled to svOneD).
///
/// For a coupled boundary condition with a cap, the contribution of the cap
/// is appended to flowrate_derivative. The linear solver reads the two vectors
/// in add_bc_mul().
///
/// @param[in,out] com_mod The simulation data. Only
///   com_mod.lhs.face[lBc.lsPtr] is modified.
/// @param[in] lBc The boundary condition.
/// @param[in] lFa The face of the boundary condition.
/// @param[in] solutions The solution states, from which the displacement and
///   the velocity are read.
void fsi_ls_upd(ComMod& com_mod, const bcType& lBc, const faceType& lFa, const SolutionStates& solutions);

/// @brief State of an energy-consistent base from the current iterate, and the
/// low-rank terms of the tangent that its dependence on the displacement gives.
///
/// The state vb = [v0, b, xbar] (9 entries) of the traction p w |J F^{-T} N|
/// (v0 + b x (x - xbar)): v0 = A / W, xbar = S1 / W and, with moment, b from
/// J b = Mend - xbar x A, where A = int_endo J F^{-T} N dA, Mend = int_endo x x
/// J F^{-T} N dA, W = int_base dmu, S1 = int_base x dmu, J the moment of
/// inertia of dmu = w |J F^{-T} N| dA about xbar (b = 0 without moment). For
/// each entry k of the state that the traction depends on, U[k] = afm af
/// dR/dvb_k (R the residual of the base, assembled at all nodes) and V[k] =
/// dvb_k/du (assembled), both com_mod.dof x tnNo: the exact tangent of the
/// condition is the local one plus sum_k U[k] V[k]^T.
///
/// @param[in] wg weights at the nodes of the base (zero elsewhere)
/// @param[in] hg -p w at the nodes of the base (the Neumann convention)
void ecb_state_and_lowrank(ComMod& com_mod, const CmMod& cm_mod, const faceType& base, const faceType& endo,
    const Vector<double>& wg, const Vector<double>& hg, const bool moment, const SolutionStates& solutions,
    Vector<double>& vb, std::vector<Array<double>>& U, std::vector<Array<double>>& V);

void global_eq_assem(ComMod& com_mod, CepMod& cep_mod, const mshType& lM, const SolutionStates& solutions);

};

#endif

