// SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
// SPDX-License-Identifier: MIT

#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/sweep_chunks/aahd_sweep_chunk_td.h"
#include "modules/linear_boltzmann_solvers/discrete_ordinates_problem/discrete_ordinates_problem.h"

namespace opensn
{

AAHDSweepChunkTD::AAHDSweepChunkTD(DiscreteOrdinatesProblem& problem, LBSGroupset& groupset)
  : AAHDSweepChunk(problem, groupset)
{
}

void
AAHDSweepChunkTD::Sweep(AngleSet& angle_set)
{
  SweepAngleSet<true>(angle_set);
}

void
AAHDSweepChunkTD::SubmitBatchRun(std::size_t lane, const std::vector<AAHD_AngleSet*>& batch)
{
  SubmitFusedBatchRun<true>(lane, batch);
}

void
AAHDSweepChunkTD::SetDestinationsFromAngularFlux(const AngleAggregation& angle_agg)
{
  // The scheduler has copied the angular flux at t^{n+1} to the host. The host copy of psi_old is
  // authoritative.
  ComputeTimeDependentDestinationsFromAngularFlux(
    angle_agg, problem_.GetPsiOldLocal(), problem_.GetTheta());
}

} // namespace opensn
