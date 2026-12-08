// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#include "eq_assem.h"

#include "all_fun.h"
#include "consts.h"
#include "lhsa.h"
#include "mat_fun.h"
#include "nn.h"
#include "utils.h"

#include "electrophysiology/cep.h"
#include "cmm.h"
#include "porous/darcy.h"
#include "fluid/fluid.h"
#include "fsi.h"
#include "thermal/heatf.h"
#include "thermal/heats.h"
#include "solid/l_elas.h"
#include "mesh.h"
#include "solid/shells.h"
#include "fluid/stokes.h"
#include "solid/sv_struct.h"
#include "solid/ustruct.h"

#include <fsils_api.hpp>

#include <math.h>

namespace eq_assem {

void b_assem_neu_bc(ComMod& com_mod, const faceType& lFa, const Vector<double>& hg, const SolutionStates& solutions)
{
  // Local aliases for solution arrays
  const auto& Do = solutions.old.get_displacement();
  const auto& Yg = solutions.intermediate.get_velocity();

  #define n_debug_b_assem_neu_bc
  #ifdef debug_b_assem_neu_bc
  DebugMsg dmsg(__func__, com_mod.cm.idcm());
  dmsg.banner();
  #endif

  using namespace consts;

  const int cEq = com_mod.cEq;
  const auto& eq = com_mod.eq[cEq];
  const int nsd = com_mod.nsd;
  const int dof = com_mod.dof;
  const int tDof = com_mod.tDof;

  const int iM = lFa.iM;
  const int eNoN = lFa.eNoN;
  const auto& msh = com_mod.msh[iM];
  auto& cDmn = com_mod.cDmn;

  for (int e = 0; e < lFa.nEl; e++) {
    int Ec = lFa.gE(e);
    cDmn = all_fun::domain(com_mod, msh, cEq, Ec);
    auto cPhys = eq.dmn[cDmn].phys;

    Vector<int> ptr(eNoN); 
    Vector<double> N(eNoN), hl(eNoN); 
    Array<double> yl(tDof,eNoN), lR(dof,eNoN); 
    Array3<double> lK(dof*dof,eNoN,eNoN);

    for (int a = 0; a < eNoN; a++) {
      int Ac = lFa.IEN(a,e);
      ptr(a) = Ac;
      hl(a) = hg(Ac);
      for (int i = 0; i < tDof; i++) {
        yl(i,a) = Yg(i,Ac);
      }
    }

    // Updating the shape functions, if neccessary
    if (lFa.eType == ElementType::NRB) {
      //CALL NRBNNXB(msh(iM), lFa, e)
    }

    for (int g = 0; g < lFa.nG; g++) {
      auto Nx = lFa.Nx.rslice(g);
      Vector<double> nV = nn::gnnb(com_mod, lFa, e, g, Nx, solutions);
      double Jac = utils::norm(nV);
      nV = nV / Jac;
      double w = lFa.w(g)*Jac;
      N  = lFa.N.col(g);

      double h = 0.0;
      Vector<double> y(tDof);

      for (int a = 0; a < eNoN; a++) {
        h = h + N(a)*hl(a);
        y = y + N(a)*yl.col(a);
      }

      switch ( cPhys) {
        case EquationType::phys_fluid:
          fluid::b_fluid(com_mod, eNoN, w, N, y, h, nV, lR, lK);
        break;

        case EquationType::phys_CMM:
          fluid::b_fluid(com_mod, eNoN, w, N, y, h, nV, lR, lK);
        break;

        case EquationType::phys_heatS:
          heats::b_heats(com_mod, eNoN, w, N, h, lR);
        break;

        case EquationType::phys_heatF:
          heatf::b_heatf(com_mod, eNoN, w, N, y, h, nV, lR, lK);
        break;

        case EquationType::phys_darcy:
          darcy::b_darcy(com_mod, eNoN, w, N, h, lR);
        break;

        case EquationType::phys_lElas:
          l_elas::b_l_elas(com_mod, eNoN, w, N, h, nV, lR);
        break;

        case EquationType::phys_struct:
          l_elas::b_l_elas(com_mod, eNoN, w, N, h, nV, lR);
        break;

        case EquationType::phys_ustruct:
          l_elas::b_l_elas(com_mod, eNoN, w, N, h, nV, lR);
        break;

        case EquationType::phys_shell:
          l_elas::b_l_elas(com_mod, eNoN, w, N, h, nV, lR);
        break;

        case EquationType::phys_mesh:
          l_elas::b_l_elas(com_mod, eNoN, w, N, h, nV, lR);
        break;

        case EquationType::phys_stokes:
          l_elas::b_l_elas(com_mod, eNoN, w, N, h, nV, lR);
        break;

        case EquationType::phys_CEP:
          cep::b_cep(com_mod, eNoN, w, N, h, lR);
        break;

        default:
          throw std::runtime_error("[b_assem_neu_bc] Undefined physics selection for assembly");
      }
    }

    eq.linear_algebra->assemble(com_mod, eNoN, ptr, lK, lR);
  }
}

/// @brief  For struct/ustruct - construct follower pressure load contribution
/// to the residual vector and stiffness matrix.
/// We use Nanson's formula to take change in normal direction with
/// deformation into account. Additional calculations based on mesh
/// need to be performed.
///
/// Reproduces 'SUBROUTINE BNEUFOLWP(lFa, hg, Dg)'
/// @param com_mod 
/// @param lBc 
/// @param lFa 
/// @param hg Pressure magnitude
/// @param Dg 
/// @brief Loop over the Gauss points of a face as b_neu_folw_p() does: for
/// each, the shape functions N and reference gradients Nx of the volume
/// element, the weight w (with the area element) and the reference unit
/// normal nV are passed to fn(e, ptr, N, Nx, w, nV).
template <typename Fn>
static void ecb_face_loop(ComMod& com_mod, const faceType& lFa, const SolutionStates& solutions, Fn fn)
{
  const int nsd = com_mod.nsd;
  const int iM = lFa.iM;
  const auto& msh = com_mod.msh[iM];
  const int eNoN = msh.eNoN;
  const int eNoNb = lFa.eNoN;

  Vector<int> ptr(eNoN);
  Array<double> xl(nsd,eNoN);
  Vector<double> N(eNoN);
  Array<double> Nxi(nsd,eNoN);
  Array<double> Nx(nsd,eNoN);

  // Parametric coordinate to start Newton's iterations from
  Vector<double> xi0(nsd);
  for (int g = 0; g < msh.nG; g++) {
    xi0 = xi0 + msh.xi.col(g);
  }
  xi0 = xi0 / static_cast<double>(msh.nG);

  for (int e = 0; e < lFa.nEl; e++) {
    int Ec = lFa.gE(e);

    for (int a = 0; a < eNoN; a++) {
      int Ac = msh.IEN(a,Ec);
      ptr(a) = Ac;
      for (int i = 0; i < nsd; i++) {
        xl(i,a) = com_mod.x(i,Ac);
      }
    }

    for (int g = 0; g < lFa.nG; g++) {
      Vector<double> xp(nsd);
      double Jac;

      for (int a = 0; a < eNoNb; a++) {
        int Ac = lFa.IEN(a,e);
        xp = xp + com_mod.x.col(Ac) * lFa.N(a,g);
      }

      auto xi = xi0;
      nn::get_nnx(nsd, msh.eType, eNoN, xl, msh.xib, msh.Nb, xp, xi, N, Nxi);

      if (g == 0 || !msh.lShpF) {
        Array<double> ksix(nsd,nsd);
        nn::gnn(eNoN, nsd, nsd, Nxi, xl, Nx, Jac, ksix);
      }

      auto Nx_g = lFa.Nx.rslice(g);
      Vector<double> nV = nn::gnnb(com_mod, lFa, e, g, Nx_g, solutions);
      Jac = utils::norm(nV);
      nV = nV / Jac;
      double w = lFa.w(g)*Jac;

      fn(e, ptr, N, Nx, w, nV);
    }
  }
}

Vector<double> ecb_face_integrals(ComMod& com_mod, const CmMod& cm_mod, const faceType& lFa,
    const Vector<double>& wg, const SolutionStates& solutions)
{
  const auto& Dg = solutions.intermediate.get_displacement();
  const int nsd = com_mod.nsd;
  const int s = com_mod.eq[com_mod.cEq].s;
  const int eNoN = com_mod.msh[lFa.iM].eNoN;

  if (nsd != 3) {
    throw std::runtime_error("[ecb_face_integrals] The energy-consistent base is implemented in 3D only.");
  }

  Vector<double> result(16);

  ecb_face_loop(com_mod, lFa, solutions,
      [&](int e, const Vector<int>& ptr, const Vector<double>& N, const Array<double>& Nx,
          double w, const Vector<double>& nV) {
    Array<double> F(3,3);
    F(0,0) = 1.0;
    F(1,1) = 1.0;
    F(2,2) = 1.0;
    double wl = 0.0;
    double x[3] = {0.0, 0.0, 0.0};

    for (int a = 0; a < eNoN; a++) {
      int Ac = ptr(a);
      wl = wl + N(a)*wg(Ac);
      for (int i = 0; i < 3; i++) {
        x[i] = x[i] + N(a)*(com_mod.x(i,Ac) + Dg(s+i,Ac));
        for (int l = 0; l < 3; l++) {
          F(i,l) = F(i,l) + Nx(l,a)*Dg(s+i,Ac);
        }
      }
    }

    double Jac = mat_fun::mat_det(F, 3);
    auto Fi = mat_fun::mat_inv(F, 3);
    double m[3];
    double nn = 0.0;

    for (int i = 0; i < 3; i++) {
      double nFi = nV(0)*Fi(0,i) + nV(1)*Fi(1,i) + nV(2)*Fi(2,i);
      m[i] = w*Jac*nFi;
      nn = nn + nFi*nFi;
    }
    const double dmu = w*Jac*sqrt(nn)*wl;

    for (int i = 0; i < 3; i++) {
      result(i) = result(i) + m[i];
      result(7+i) = result(7+i) + dmu*x[i];
    }
    result(3) = result(3) + dmu;
    result(4) = result(4) + x[1]*m[2] - x[2]*m[1];
    result(5) = result(5) + x[2]*m[0] - x[0]*m[2];
    result(6) = result(6) + x[0]*m[1] - x[1]*m[0];
    result(10) = result(10) + dmu*x[0]*x[0];
    result(11) = result(11) + dmu*x[1]*x[1];
    result(12) = result(12) + dmu*x[2]*x[2];
    result(13) = result(13) + dmu*x[0]*x[1];
    result(14) = result(14) + dmu*x[1]*x[2];
    result(15) = result(15) + dmu*x[2]*x[0];
  });

  return com_mod.cm.reduce(cm_mod, result);
}

void ecb_state_and_lowrank(ComMod& com_mod, const CmMod& cm_mod, const faceType& base, const faceType& endo,
    const Vector<double>& wg, const Vector<double>& hg, const bool moment, const SolutionStates& solutions,
    Vector<double>& vb, std::vector<Array<double>>& U, std::vector<Array<double>>& V)
{
  using namespace consts;
  const auto& Dg = solutions.intermediate.get_displacement();
  const int nsd = com_mod.nsd;
  const int dof = com_mod.dof;
  const int tnNo = com_mod.tnNo;
  const auto& eq = com_mod.eq[com_mod.cEq];
  const int s = eq.s;
  const int eNoN = com_mod.msh[base.iM].eNoN;
  const double af = eq.af * eq.gam * com_mod.dt;
  const double afm = af / eq.am;

  if (nsd != 3) {
    throw std::runtime_error("[ecb_state_and_lowrank] The energy-consistent base is implemented in 3D only.");
  }

  // Kinematics at a Gauss point of a face
  struct Point {
    double J, nn, x[3], nFi[3];
    Array<double> NxFi;
  };
  auto point = [&](const Vector<int>& ptr, const Vector<double>& N, const Array<double>& Nx,
                   const Vector<double>& nV) {
    Point p;
    Array<double> F(3,3);
    F(0,0) = 1.0;
    F(1,1) = 1.0;
    F(2,2) = 1.0;
    for (int i = 0; i < 3; i++) {
      p.x[i] = 0.0;
    }
    for (int a = 0; a < eNoN; a++) {
      int Ac = ptr(a);
      for (int i = 0; i < 3; i++) {
        p.x[i] += N(a)*(com_mod.x(i,Ac) + Dg(s+i,Ac));
        for (int l = 0; l < 3; l++) {
          F(i,l) = F(i,l) + Nx(l,a)*Dg(s+i,Ac);
        }
      }
    }
    p.J = mat_fun::mat_det(F, 3);
    auto Fi = mat_fun::mat_inv(F, 3);
    p.NxFi.resize(3,eNoN);
    for (int a = 0; a < eNoN; a++) {
      for (int i = 0; i < 3; i++) {
        p.NxFi(i,a) = Nx(0,a)*Fi(0,i) + Nx(1,a)*Fi(1,i) + Nx(2,a)*Fi(2,i);
      }
    }
    double nn = 0.0;
    for (int i = 0; i < 3; i++) {
      p.nFi[i] = nV(0)*Fi(0,i) + nV(1)*Fi(1,i) + nV(2)*Fi(2,i);
      nn += p.nFi[i]*p.nFi[i];
    }
    p.nn = sqrt(nn);
    return p;
  };

  // Integrals and their derivatives with respect to the nodal displacements:
  // q = [A (3), Mend (3), W, S1 (3), S2 (6: 00 11 22 01 12 20)], dq[k](j,a)
  Vector<double> q(16);
  std::vector<Array<double>> dq(16, Array<double>(3,tnNo));

  ecb_face_loop(com_mod, endo, solutions,
      [&](int e, const Vector<int>& ptr, const Vector<double>& N, const Array<double>& Nx,
          double w, const Vector<double>& nV) {
    auto p = point(ptr, N, Nx, nV);
    double m[3] = {p.J*p.nFi[0], p.J*p.nFi[1], p.J*p.nFi[2]};
    for (int k = 0; k < 3; k++) {
      q(k) += w*m[k];
    }
    q(3) += w*(p.x[1]*m[2] - p.x[2]*m[1]);
    q(4) += w*(p.x[2]*m[0] - p.x[0]*m[2]);
    q(5) += w*(p.x[0]*m[1] - p.x[1]*m[0]);

    for (int b = 0; b < eNoN; b++) {
      int Bc = ptr(b);
      for (int j = 0; j < 3; j++) {
        // dm_k/du_jb = J (NxFi(j,b) nFi(k) - nFi(j) NxFi(k,b)), dx/du_jb = e_j N_b
        double dm[3];
        for (int k = 0; k < 3; k++) {
          dm[k] = p.J*(p.NxFi(j,b)*p.nFi[k] - p.nFi[j]*p.NxFi(k,b));
          dq[k](j,Bc) += w*dm[k];
        }
        double dx[3] = {0.0, 0.0, 0.0};
        dx[j] = N(b);
        dq[3](j,Bc) += w*(dx[1]*m[2] - dx[2]*m[1] + p.x[1]*dm[2] - p.x[2]*dm[1]);
        dq[4](j,Bc) += w*(dx[2]*m[0] - dx[0]*m[2] + p.x[2]*dm[0] - p.x[0]*dm[2]);
        dq[5](j,Bc) += w*(dx[0]*m[1] - dx[1]*m[0] + p.x[0]*dm[1] - p.x[1]*dm[0]);
      }
    }
  });

  ecb_face_loop(com_mod, base, solutions,
      [&](int e, const Vector<int>& ptr, const Vector<double>& N, const Array<double>& Nx,
          double w, const Vector<double>& nV) {
    auto p = point(ptr, N, Nx, nV);
    double wl = 0.0;
    for (int a = 0; a < eNoN; a++) {
      wl += N(a)*wg(ptr(a));
    }
    const double mu = w*wl*p.J*p.nn;
    const double* x = p.x;
    q(6) += mu;
    for (int c = 0; c < 3; c++) {
      q(7+c) += mu*x[c];
    }
    q(10) += mu*x[0]*x[0];
    q(11) += mu*x[1]*x[1];
    q(12) += mu*x[2]*x[2];
    q(13) += mu*x[0]*x[1];
    q(14) += mu*x[1]*x[2];
    q(15) += mu*x[2]*x[0];

    for (int b = 0; b < eNoN; b++) {
      int Bc = ptr(b);
      const double nb = p.NxFi(0,b)*p.nFi[0] + p.NxFi(1,b)*p.nFi[1] + p.NxFi(2,b)*p.nFi[2];
      for (int j = 0; j < 3; j++) {
        // d(J |F^{-T} N|)/du_jb, dx/du_jb = e_j N_b
        const double dmu = w*wl*p.J*(p.NxFi(j,b)*p.nn - p.nFi[j]*nb/p.nn);
        double dx[3] = {0.0, 0.0, 0.0};
        dx[j] = N(b);
        dq[6](j,Bc) += dmu;
        for (int c = 0; c < 3; c++) {
          dq[7+c](j,Bc) += dmu*x[c] + mu*dx[c];
        }
        dq[10](j,Bc) += dmu*x[0]*x[0] + mu*2.0*dx[0]*x[0];
        dq[11](j,Bc) += dmu*x[1]*x[1] + mu*2.0*dx[1]*x[1];
        dq[12](j,Bc) += dmu*x[2]*x[2] + mu*2.0*dx[2]*x[2];
        dq[13](j,Bc) += dmu*x[0]*x[1] + mu*(dx[0]*x[1] + x[0]*dx[1]);
        dq[14](j,Bc) += dmu*x[1]*x[2] + mu*(dx[1]*x[2] + x[1]*dx[2]);
        dq[15](j,Bc) += dmu*x[2]*x[0] + mu*(dx[2]*x[0] + x[2]*dx[0]);
      }
    }
  });

  q = com_mod.cm.reduce(cm_mod, q);
  for (auto& d : dq) {
    all_fun::commu(com_mod, d);
  }

  // State
  const double W = q(6);
  if (!(W > 0.0)) {
    throw std::runtime_error("[ecb_state_and_lowrank] The weighted area of the energy-consistent base '" +
        base.name + "' is not positive.");
  }
  const double A[3] = {q(0), q(1), q(2)};
  const double Me[3] = {q(3), q(4), q(5)};
  const double xb[3] = {q(7)/W, q(8)/W, q(9)/W};
  double bv[3] = {0.0, 0.0, 0.0};
  Array<double> Jm(3,3), Ji(3,3);
  auto S2 = [&](const Vector<double>& v, int i, int j) {
    static const int idx[3][3] = {{10, 13, 15}, {13, 11, 14}, {15, 14, 12}};
    return v(idx[i][j]);
  };
  if (moment) {
    const double tr = q(10) + q(11) + q(12);
    const double xx = xb[0]*xb[0] + xb[1]*xb[1] + xb[2]*xb[2];
    for (int i = 0; i < 3; i++) {
      for (int j = 0; j < 3; j++) {
        Jm(i,j) = (i == j ? tr - W*xx : 0.0) - (S2(q,i,j) - W*xb[i]*xb[j]);
      }
    }
    Ji = mat_fun::mat_inv(Jm, 3);
    const double rhs[3] = {Me[0] - (xb[1]*A[2] - xb[2]*A[1]),
                           Me[1] - (xb[2]*A[0] - xb[0]*A[2]),
                           Me[2] - (xb[0]*A[1] - xb[1]*A[0])};
    for (int i = 0; i < 3; i++) {
      bv[i] = Ji(i,0)*rhs[0] + Ji(i,1)*rhs[1] + Ji(i,2)*rhs[2];
    }
  }
  vb.resize(9);
  for (int i = 0; i < 3; i++) {
    vb(i) = A[i]/W;
    vb(3+i) = bv[i];
    vb(6+i) = xb[i];
  }

  // V: derivatives of the state (only v0 without moment)
  const int nk = moment ? 9 : 3;
  V.assign(nk, Array<double>(dof,tnNo));
  Vector<double> d(16);
  for (int a = 0; a < tnNo; a++) {
    for (int j = 0; j < 3; j++) {
      bool any = false;
      for (int k = 0; k < 16; k++) {
        d(k) = dq[k](j,a);
        any = any || (d(k) != 0.0);
      }
      if (!any) {
        continue;
      }
      const double dW = d(6);
      double dv0[3], dxb[3];
      for (int i = 0; i < 3; i++) {
        dv0[i] = d(i)/W - A[i]*dW/(W*W);
        dxb[i] = d(7+i)/W - q(7+i)*dW/(W*W);
        V[i](j,a) = dv0[i];
      }
      if (!moment) {
        continue;
      }
      const double dtr = d(10) + d(11) + d(12);
      const double xx = xb[0]*xb[0] + xb[1]*xb[1] + xb[2]*xb[2];
      const double xdx = xb[0]*dxb[0] + xb[1]*dxb[1] + xb[2]*dxb[2];
      double dJ[3][3];
      for (int r = 0; r < 3; r++) {
        for (int c = 0; c < 3; c++) {
          dJ[r][c] = (r == c ? dtr - dW*xx - 2.0*W*xdx : 0.0)
                   - (S2(d,r,c) - dW*xb[r]*xb[c] - W*(dxb[r]*xb[c] + xb[r]*dxb[c]));
        }
      }
      const double dA[3] = {d(0), d(1), d(2)};
      double t[3];
      t[0] = d(3) - (dxb[1]*A[2] - dxb[2]*A[1]) - (xb[1]*dA[2] - xb[2]*dA[1]);
      t[1] = d(4) - (dxb[2]*A[0] - dxb[0]*A[2]) - (xb[2]*dA[0] - xb[0]*dA[2]);
      t[2] = d(5) - (dxb[0]*A[1] - dxb[1]*A[0]) - (xb[0]*dA[1] - xb[1]*dA[0]);
      for (int r = 0; r < 3; r++) {
        t[r] -= dJ[r][0]*bv[0] + dJ[r][1]*bv[1] + dJ[r][2]*bv[2];
      }
      for (int i = 0; i < 3; i++) {
        V[3+i](j,a) = Ji(i,0)*t[0] + Ji(i,1)*t[1] + Ji(i,2)*t[2];
        V[6+i](j,a) = dxb[i];
      }
    }
  }

  // U: derivatives of the residual of the base with respect to the state,
  // times afm af (the factor of the tangent of ustruct)
  std::vector<Array<double>> G(nk, Array<double>(3,tnNo));
  ecb_face_loop(com_mod, base, solutions,
      [&](int e, const Vector<int>& ptr, const Vector<double>& N, const Array<double>& Nx,
          double w, const Vector<double>& nV) {
    auto p = point(ptr, N, Nx, nV);
    double h = 0.0;
    for (int a = 0; a < eNoN; a++) {
      h += N(a)*hg(ptr(a));
    }
    const double wl = w*p.J*h*p.nn;
    const double r[3] = {p.x[0] - xb[0], p.x[1] - xb[1], p.x[2] - xb[2]};
    for (int k = 0; k < nk; k++) {
      double dv[3] = {0.0, 0.0, 0.0};
      if (k < 3) {
        dv[k] = 1.0;
      } else if (k < 6) {
        // e_j x r
        const int jj = k - 3;
        double ej[3] = {0.0, 0.0, 0.0};
        ej[jj] = 1.0;
        dv[0] = ej[1]*r[2] - ej[2]*r[1];
        dv[1] = ej[2]*r[0] - ej[0]*r[2];
        dv[2] = ej[0]*r[1] - ej[1]*r[0];
      } else {
        // -(b x e_j)
        const int jj = k - 6;
        double ej[3] = {0.0, 0.0, 0.0};
        ej[jj] = 1.0;
        dv[0] = -(bv[1]*ej[2] - bv[2]*ej[1]);
        dv[1] = -(bv[2]*ej[0] - bv[0]*ej[2]);
        dv[2] = -(bv[0]*ej[1] - bv[1]*ej[0]);
      }
      for (int a = 0; a < eNoN; a++) {
        int Ac = ptr(a);
        for (int i = 0; i < 3; i++) {
          G[k](i,Ac) += wl*N(a)*dv[i];
        }
      }
    }
  });

  U.assign(nk, Array<double>(dof,tnNo));
  for (int k = 0; k < nk; k++) {
    all_fun::commu(com_mod, G[k]);
    for (int a = 0; a < tnNo; a++) {
      for (int i = 0; i < 3; i++) {
        U[k](i,a) = afm*af*G[k](i,a);
      }
    }
  }
}

void b_neu_ecb(ComMod& com_mod, const faceType& lFa, const Vector<double>& hg, const Vector<double>& vb,
    const SolutionStates& solutions)
{
  using namespace consts;
  const auto& Dg = solutions.intermediate.get_displacement();

  const int cEq = com_mod.cEq;
  const int nsd = com_mod.nsd;
  const int dof = com_mod.dof;
  const int tDof = com_mod.tDof;
  const int iM = lFa.iM;
  const auto& msh = com_mod.msh[iM];
  const int eNoN = msh.eNoN;
  auto& eq = com_mod.eq[cEq];
  auto& cDmn = com_mod.cDmn;

  if (nsd != 3) {
    throw std::runtime_error("[b_neu_ecb] The energy-consistent base is implemented in 3D only.");
  }
  const int cEq_s = eq.s;

  Vector<double> hl(eNoN);
  Array<double> dl(tDof,eNoN);
  Array<double> lR(dof,eNoN);
  Array3<double> lK(dof*dof,eNoN,eNoN);
  Array3<double> lKd(dof*nsd,eNoN,eNoN);
  int e_cur = -1;
  Vector<int> ptr_cur(eNoN);

  auto assemble = [&]() {
    if (e_cur >= 0) {
      ustruct::ustruct_do_assem(com_mod, eNoN, ptr_cur, lKd, lK, lR);
    }
  };

  ecb_face_loop(com_mod, lFa, solutions,
      [&](int e, const Vector<int>& ptr, const Vector<double>& N, const Array<double>& Nx,
          double w, const Vector<double>& nV) {
    if (e != e_cur) {
      assemble();
      e_cur = e;
      ptr_cur = ptr;
      cDmn = all_fun::domain(com_mod, msh, cEq, lFa.gE(e));  // Changes global
      if (eq.dmn[cDmn].phys != EquationType::phys_ustruct) {
        throw std::runtime_error("[b_neu_ecb] The energy-consistent base is implemented for ustruct only.");
      }
      lR = 0.0;
      lK = 0.0;
      lKd = 0.0;
      for (int a = 0; a < eNoN; a++) {
        int Ac = ptr(a);
        hl(a) = hg(Ac);
        for (int i = 0; i < tDof; i++) {
          dl(i,a) = Dg(i,Ac);
        }
      }
    }
    Vector<double> xg(3);
    for (int a = 0; a < eNoN; a++) {
      int Ac = ptr(a);
      for (int i = 0; i < 3; i++) {
        xg(i) = xg(i) + N(a)*(com_mod.x(i,Ac) + Dg(cEq_s+i,Ac));
      }
    }
    ustruct::b_ustruct_ecb_3d(com_mod, eNoN, w, N, Nx, dl, hl, nV, xg, vb, lR, lK, lKd);
  });
  assemble();
}

void b_neu_folw_p(ComMod& com_mod, const bcType& lBc, const faceType& lFa, const Vector<double>& hg, const SolutionStates& solutions)
{
  using namespace consts;
  using namespace utils;
  const auto& Dg = solutions.intermediate.get_displacement();

  #define n_debug_b_neu_folw_p
  #ifdef debug_b_neu_folw_p 
  DebugMsg dmsg(__func__, com_mod.cm.idcm());
  dmsg.banner();
  dmsg << "lFa.name: " << lFa.name;
  #endif

  const int cEq = com_mod.cEq;
  const int nsd = com_mod.nsd;
  const int dof = com_mod.dof;
  const int tDof = com_mod.tDof;

  const int iM = lFa.iM;
  const auto& msh = com_mod.msh[iM];
  const int eNoN = msh.eNoN;
  const int eNoNb = lFa.eNoN;

  auto& eq = com_mod.eq[cEq];
  auto& cDmn = com_mod.cDmn;

  #ifdef debug_b_neu_folw_p 
  dmsg << "nsd: " << nsd;
  dmsg << "eNoN: " << nsd;
  #endif

  for (int e = 0; e < lFa.nEl; e++) {
    int Ec = lFa.gE(e);
    cDmn = all_fun::domain(com_mod, msh, cEq, Ec);  // Changes global
    auto cPhys = eq.dmn[cDmn].phys;

    Vector<int> ptr(eNoN); 
    Vector<double> hl(eNoN); 
    Array<double> xl(nsd,eNoN); 
    Array<double> dl(tDof,eNoN);
    Vector<double> N(eNoN); 
    Array<double> Nxi(nsd,eNoN); 
    Array<double> Nx(nsd,eNoN); 
    Array<double> lR(dof,eNoN);
    Array3<double> lK(dof*dof,eNoN,eNoN);
    Array3<double> lKd;

    if (cPhys == EquationType::phys_ustruct) {
      lKd.resize(dof*nsd,eNoN,eNoN);
    }

    // Create local copies
    for (int a = 0; a < eNoN; a++) {
      int Ac = msh.IEN(a,Ec);
      ptr(a) = Ac;
      hl(a) = hg(Ac);

      for (int i = 0; i < nsd; i++) {
        xl(i,a) = com_mod.x(i,Ac);
      }

      for (int i = 0; i < tDof; i++) {
        dl(i,a) = Dg(i,Ac);
      }
    }

    // Initialize parameteric coordinate for Newton's iterations
    Vector<double> xi0(nsd);
    for (int g = 0; g < msh.nG; g++) {
      xi0 = xi0 + msh.xi.col(g);
    }
    xi0 = xi0 / static_cast<double>(msh.nG);

    for (int g = 0; g < lFa.nG; g++) {
      Vector<double> xp(nsd);
      double Jac;

      for (int a = 0; a < eNoNb; a++) {
        int Ac = lFa.IEN(a,e);
        xp = xp + com_mod.x.col(Ac) * lFa.N(a,g);
      }

      auto xi = xi0;
      nn::get_nnx(nsd, msh.eType, eNoN, xl, msh.xib, msh.Nb, xp, xi, N, Nxi);

      if (g == 0 || !msh.lShpF) {
        Array<double> ksix(nsd,nsd);
        nn::gnn(eNoN, nsd, nsd, Nxi, xl, Nx, Jac, ksix);
      }

      // Get surface normal vector
      auto Nx_g = lFa.Nx.rslice(g);
      Vector<double> nV = nn::gnnb(com_mod, lFa, e, g, Nx_g, solutions);
      Jac = utils::norm(nV);
      nV = nV / Jac;
      double w = lFa.w(g)*Jac;

      // Compute residual and tangent contributions
      if (cPhys == EquationType::phys_ustruct) {
        if (nsd == 3) {
          ustruct::b_ustruct_3d(com_mod, eNoN, w, N, Nx, dl, hl, nV, lR, lK, lKd);
        } else {
          ustruct::b_ustruct_2d(com_mod, eNoN, w, N, Nx, dl, hl, nV, lR, lK, lKd);
        }

      } else if (cPhys == EquationType::phys_struct) {
        if (nsd == 3) {
          struct_ns::b_struct_3d(com_mod, eNoN, w, N, Nx, dl, hl, nV, lR, lK);
        } else {
          struct_ns::b_struct_2d(com_mod, eNoN, w, N, Nx, dl, hl, nV, lR, lK);
        }
      }
    }

    if (cPhys == EquationType::phys_ustruct) {
      ustruct::ustruct_do_assem(com_mod, eNoN, ptr, lKd, lK, lR);
    } else if (cPhys == EquationType::phys_struct) {
      eq.linear_algebra->assemble(com_mod, eNoN, ptr, lK, lR);
    }
  }
}

void fsi_ls_upd(ComMod& com_mod, const bcType& lBc, const faceType& lFa, const SolutionStates& solutions)
{
  using namespace consts;
  using namespace utils;
  using namespace fsi_linear_solver;

  #define n_debug_fsi_ls_upd
  #ifdef debug_fsi_ls_upd
  DebugMsg dmsg(__func__, com_mod.cm.idcm());
  dmsg.banner();
  dmsg << "lFa.name: " << lFa.name;
  #endif

  int nsd = com_mod.nsd;
  int tnNo = com_mod.tnNo;
  int nNo = lFa.nNo;

  // Load that a unit pressure on the face puts on each node: the surface
  // integral of the shape function times the normal vector. It is taken in
  // the intermediate configuration, where the residual of the follower
  // pressure load is assembled.
  Array<double> unit_pressure_load(nsd, tnNo);
  Array<double> unit_pressure_load_on_face_nodes(nsd, nNo);

  const auto &eq = com_mod.eq[com_mod.cEq];
  const auto &Yn = solutions.current.get_velocity();

  // The flow rate of a struct equation coupled to svZeroD is integrated on the
  // deformed face, so it also depends on the displacement.
  const bool flowrate_depends_on_displacement =
      (eq.phys == EquationType::phys_struct) &&
      utils::btest(lBc.bType,
                   static_cast<int>(BoundaryConditionType::bType_Coupled));

  // Derivative of the flow rate with respect to the nodal velocities: the
  // surface integral of the shape function times the normal vector, in the
  // configuration at the end of the time step. Where the flow rate depends on
  // the displacement, its derivative with respect to the nodal displacements is
  // added, with the velocity held fixed. It is multiplied by beta*dt/gamma,
  // the change of displacement per unit change of velocity that an increment
  // of the unknown produces.
  Array<double> flowrate_derivative(nsd, tnNo);
  Array<double> flowrate_derivative_on_face_nodes(nsd, nNo);
  const double displacement_per_velocity = eq.beta * com_mod.dt / eq.gam;

  // Updating the value of the surface integrals using the deformed
  // configurations
  unit_pressure_load = 0.0;
  for (int e = 0; e < lFa.nEl; e++) {
    for (int g = 0; g < lFa.nG; g++) {
      const auto Nx = lFa.Nx.rslice(g);
      const Vector<double> n = nn::gnnb(
          com_mod, lFa, e, g, Nx, solutions,
          MechanicalConfigurationType::new_timestep, com_mod.eq[com_mod.cEq].s);

      const Vector<double> n_intermediate =
          nn::gnnb(com_mod, lFa, e, g, Nx, solutions,
                   MechanicalConfigurationType::intermediate_timestep, eq.s);

      for (int a = 0; a < lFa.eNoN; a++) {
        int Ac = lFa.IEN(a,e);
        for (int i = 0; i < nsd; i++) {
          unit_pressure_load(i, Ac) +=
              lFa.N(a, g) * lFa.w(g) * n_intermediate(i);
          flowrate_derivative(i, Ac) += lFa.N(a, g) * lFa.w(g) * n(i);
        }
      }

      if (flowrate_depends_on_displacement) {
        const auto derivative_of_normal =
            nn::derivative_of_outward_normal_wrt_position(
                com_mod, lFa, e, Nx, solutions,
                MechanicalConfigurationType::new_timestep, eq.s);

        // Retrieve the velocity at the Gauss point
        Vector<double> velocity(nsd);
        for (int a = 0; a < lFa.eNoN; a++) {
          int Ac = lFa.IEN(a, e);
          for (int i = 0; i < nsd; i++) {
            velocity(i) += lFa.N(a, g) * Yn(eq.s + i, Ac);
          }
        }

        // The flow rate density is velocity . normal, so its derivative with
        // respect to the node positions is velocity . derivative_of_normal
        for (int a = 0; a < lFa.eNoN; a++) {
          int Ac = lFa.IEN(a, e);
          for (int i = 0; i < nsd; i++) {
            for (int j = 0; j < nsd; j++) {
              flowrate_derivative(i, Ac) += displacement_per_velocity *
                                            lFa.w(g) * velocity(j) *
                                            derivative_of_normal(j, i, a);
            }
          }
        }
      }
    }
  }

  for (int a = 0; a < lFa.nNo; a++) {
    int Ac = lFa.gN(a);
    unit_pressure_load_on_face_nodes.set_col(a, unit_pressure_load.col(Ac));
    flowrate_derivative_on_face_nodes.set_col(a, flowrate_derivative.col(Ac));
  }

  // Update the unit pressure load and the flow rate derivative of lhs.face(i)
  fsils_bc_update(com_mod.lhs, lBc.lsPtr, unit_pressure_load_on_face_nodes,
                  flowrate_derivative_on_face_nodes);

  // If this is a Coupled BC with a cap, append the cap contribution to the
  // flow rate derivative of the linear solver face
  if (utils::btest(lBc.bType, static_cast<int>(BoundaryConditionType::bType_Coupled))) {
    auto& face = com_mod.lhs.face[lBc.lsPtr];
    auto cfg = MechanicalConfigurationType::new_timestep;

    auto& cpl = lBc.coupled_bc;
    if (cpl.has_cap()) {
      cpl.append_cap_flowrate_derivative(
          com_mod, face, cfg,
          flowrate_depends_on_displacement ? displacement_per_velocity : 0.0);
    }
  }
}

/// @brief This routine assembles the equation on a given mesh.
///
/// Ag(tDof,tnNo), Yg(tDof,tnNo), Dg(tDof,tnNo) are taken from solutions.intermediate.
//
void global_eq_assem(ComMod& com_mod, CepMod& cep_mod, const mshType& lM, const SolutionStates& solutions)
{
  #define n_debug_global_eq_assem
  #ifdef debug_global_eq_assem
  DebugMsg dmsg(__func__, com_mod.cm.idcm());
  dmsg.banner();
  dmsg << "lM.name: " << lM.name;
  com_mod.timer.set_time();
  #endif

  using namespace consts;

  int cEq = com_mod.cEq;
  auto& eq = com_mod.eq[cEq];
  #ifdef debug_global_eq_assem
  dmsg << "cEq: " << cEq;
  dmsg << "eq.sym: " << eq.sym;
  dmsg << "eq.phys: " << eq.phys;
  #endif

  switch (eq.phys) {

    case EquationType::phys_fluid:
      fluid::construct_fluid(com_mod, lM, solutions);
    break;

    case EquationType::phys_heatF:
      heatf::construct_heatf(com_mod, lM, solutions);
    break;

    case EquationType::phys_heatS:
      heats::construct_heats(com_mod, lM, solutions);
    break;

    case EquationType::phys_darcy:
      darcy::construct_darcy(com_mod, lM, solutions);
    break;

    case EquationType::phys_lElas:
      l_elas::construct_l_elas(com_mod, lM, solutions);
    break;

    case EquationType::phys_struct:
      struct_ns::construct_dsolid(com_mod, cep_mod, lM, solutions);
    break;

    case EquationType::phys_ustruct:
      ustruct::construct_usolid(com_mod, cep_mod, lM, solutions);
    break;

    case EquationType::phys_CMM:
      cmm::construct_cmm(com_mod, lM, solutions);
    break;

    case EquationType::phys_shell:
      shells::construct_shell(com_mod, lM, solutions);
    break;

    case EquationType::phys_FSI:
      fsi::construct_fsi(com_mod, cep_mod, lM, solutions);
    break;

    case EquationType::phys_mesh:
      mesh::construct_mesh(com_mod, cep_mod, lM, solutions);
    break;

    case EquationType::phys_CEP:
      cep::construct_cep(com_mod, cep_mod, lM, solutions);
    break;

    case EquationType::phys_stokes:
      stokes::construct_stokes(com_mod, lM, solutions);
    break;

    default:
      throw std::runtime_error("[global_eq_assem] Undefined physics selection for assembly");
  } 

  #ifdef debug_global_eq_assem
  double elapsed_time = com_mod.timer.get_elapsed_time();
  dmsg << "elapsed_time: " << elapsed_time;
  #endif
}

};

