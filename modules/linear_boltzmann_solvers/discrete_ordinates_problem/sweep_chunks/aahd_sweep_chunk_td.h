// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#pragma once

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/aahd_sweep_chunk.h"

namespace opensn
{

/**
 * Device AAH sweep chunk for a step of the theta scheme.
 *
 * With tau = inverse_velocity / (theta * dt), each sweep solves for psi at t^{n+theta} with
 * sigma_t + tau, and adds tau * psi_old to the source when the right-hand-side time term is on.
 * The scalar flux moments, outflows, and downwind fluxes use psi at t^{n+theta}. The angular-flux
 * storage receives psi at t^{n+1}, (psi + (theta - 1) * psi_old) / theta. This matches the host
 * chunk AAHSweepChunkTD.
 */
class AAHDSweepChunkTD : public AAHDSweepChunk
{
public:
  AAHDSweepChunkTD(DiscreteOrdinatesProblem& problem, LBSGroupset& groupset);

  void Sweep(AngleSet& angle_set) override;
  void SubmitBatchRun(std::size_t lane, const std::vector<AAHD_AngleSet*>& batch) override;
  bool IsTimeDependent() const override { return true; }
  void SetDestinationsFromAngularFlux(const AngleAggregation& angle_agg) override;
};

} // namespace opensn
