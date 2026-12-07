// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/aahd_sweep_chunk.h"
#include <memory>

namespace opensn
{

/**
 * Device AAH sweep chunk for a step of the theta scheme.
 *
 * With tau = inverse_velocity / (theta * dt), each sweep solves for psi at t^{n+theta} with
 * sigma_t + tau, and adds tau * psi^n to the source when the right-hand-side time term is on.
 * The scalar flux moments, outflows, and downwind fluxes use psi at t^{n+theta}. This matches the
 * host chunk AAHSweepChunkTD.
 *
 * The problem's angular flux holds psi^n, which every sweep of a step reads. Only the last sweep
 * of the step (SweepChunk::AdvanceAngularFlux) writes it, overwriting psi^n in place with psi^{n+1}
 * = (psi^{n+theta} + (theta - 1) * psi^n) / theta, and only that sweep copies it to the host.
 * With deterministic sweeps, every sweep writes psi^{n+1} to a separate device buffer instead, and
 * the last sweep of the step copies it to the angular flux.
 */
class AAHDSweepChunkTD : public AAHDSweepChunk
{
public:
  AAHDSweepChunkTD(DiscreteOrdinatesProblem& problem, LBSGroupset& groupset);

  void BeginSweep() override;
  void Sweep(AngleSet& angle_set) override;
  void SubmitBatchRun(std::size_t lane, const std::vector<AAHD_AngleSet*>& batch) override;
  bool IsTimeDependent() const override { return true; }
  PsiLocalStorage* GetAngularFluxStore() override;
  void SetDestinationsFromAngularFlux(const AngleAggregation& angle_agg) override;

private:
  /**
   * With deterministic sweeps, the angular flux psi^{n+1} of each sweep, from which the flux
   * moments are rebuilt. Otherwise null.
   */
  std::unique_ptr<PsiLocalStorage> deterministic_psi_;
};

} // namespace opensn
