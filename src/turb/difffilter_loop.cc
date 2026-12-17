/* turb/difffilter_loop.cc — DiffFilterSpec / DynDiffSpec host hooks + the two
 * toplevel callers for the runner-template port of difffilter_evaluate_gpu /
 * dynamicdiff_evaluate_gpu.
 *
 * Device-callable hooks (pair_kernel, zero_accum, load_active, load_neighbor)
 * live in difffilter_loop.h so the runner instantiates them from GPU TUs.
 * This file owns: is_active, search_radius, populate_call_scalars,
 * apply_active_writeback, merge_accum, symmetric_neighbor_radius_scale,
 * and the toplevels.
 *
 * Replaces turb/difffilter_gpu.cc.
 *
 * Written by Phil Hopkins (phopkins@caltech.edu) for GIZMO.
 */
#include <mpi.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <Kokkos_Core.hpp>

#include "../declarations/gpu_all_mirror.h"  /* MUST precede allvars.h: installs device-pass `#define All AllDeviceMirror` redirect before cell_data.h is parsed */
#include "../declarations/allvars.h"
#include "../declarations/gpu_dispatch_templates.h"
#include "../core/proto.h"
#include "../system/gpu_particles_arena.h"
#include "../mesh/kernel.h"            /* MUST precede difffilter_loop.h (no include guards) */
#include "../hydro/gradient_functions.h"
#include "../mesh/neighbor_loop_runner.h"
#include "../hydro/hydro_corridor.h"   /* mode + external_csr accessors */
#include "difffilter_loop.h"

#ifdef TURB_DIFF_DYNAMIC


/* ============================================================================
 * DiffFilterSpec host hooks.
 * ========================================================================== */

/* is_active — legacy dynamic_diff_vel_calc active filter (gas, live, massive). */
/* is_active — gas + massive. This is character-identical to the predicate the
 * hydro corridor builds its shared row list from, which is what lets this loop
 * consume that list directly. The legacy TimeBin >= 0 test is gone: TimeBin is
 * driven negative only as a transient done-marker inside the density kernel
 * radius iteration, and ActiveParticleList is walked out of the per-bin lists,
 * so an active particle always carries a non-negative bin. Keeping the test
 * would only make this predicate disagree with the corridor's. */
bool DiffFilterSpec::is_active(int i)
{
    if (P[i].Type != 0)   return false;
    if (P[i].Mass <= 0)   return false;
    return true;
}

/* search_radius — wide dynamic-diffusion kernel: fac * P[i].KernelRadius. */
double DiffFilterSpec::search_radius(const neighbor_loop_args& args,
                                     int /*active_slot*/, int i)
{
    return nlr_host_all_ptr()->TurbDynamicDiffFac * (double)args.P[i].KernelRadius;
}

DiffFilterSpec::CallScalars
DiffFilterSpec::populate_call_scalars(const neighbor_loop_args& /*args*/)
{
    CallScalars s;
    s.common            = nlr_common_scalars_from_all();
    s.turb_dyn_diff_fac = nlr_host_all_ptr()->TurbDynamicDiffFac;
    return s;
}

/* apply_active_writeback — scatter directly into CellP[i]. The preloop
 * (dynamic_diff_vel_calc_initial_operations_preloop) pre-zeroes Norm_hat /
 * FilterWidth_bar / MaxDistance_for_grad and seeds Velocity_bar = VelPred /
 * TurbDynamicDiffSmoothing, so += / max-merge here matches the legacy
 * scatter in dynamic_diffusion_velocities.cc:82-88. */
void DiffFilterSpec::apply_active_writeback(const neighbor_loop_args& args,
                                            int /*active_slot*/, int i,
                                            const AccumData& accum)
{
    struct gas_cell_data& C = args.CellP[i];
    C.Norm_hat += accum.norm_hat;
    for (int k = 0; k < 3; k++) C.Velocity_bar[k] += accum.velocity_bar_delta[k];
    if (accum.filter_width_bar  > C.FilterWidth_bar)
        C.FilterWidth_bar = (MyFloat)accum.filter_width_bar;
    if (accum.max_dist_for_grad > C.MaxDistance_for_grad)
        C.MaxDistance_for_grad = (MyFloat)accum.max_dist_for_grad;
}

bool DiffFilterSpec::device_writeback_enabled(const neighbor_loop_args& /*args*/, int num_active)
{
    return (!gizmo_gpu_default_space_is_host()
            && num_active > 0
            && gizmo_particle_storage_is_device_resident()
            && gizmo_particle_storage_device_reads_in_place());
}

void DiffFilterSpec::apply_active_writeback_device(const neighbor_loop_args& /*args*/,
                                                   const int *d_active_chunk,
                                                   int /*chunk_offset*/,
                                                   int chunk_count,
                                                   const AccumData *d_accums,
                                                   struct particle_data * /*P_canon*/,
                                                   struct gas_cell_data *CellP_canon)
{
    if(chunk_count <= 0) {return;}
    GIZMO_GPU_ENSURE_ALL_FRESH();
    Kokkos::parallel_for("difffilter_dev_wb", chunk_count, KOKKOS_LAMBDA(const int kk) {
        const int i = d_active_chunk[kk];
        const AccumData &accum = d_accums[kk];
        struct gas_cell_data &C = CellP_canon[i];
        C.Norm_hat += accum.norm_hat;
        for(int k = 0; k < 3; k++) {C.Velocity_bar[k] += accum.velocity_bar_delta[k];}
        if(accum.filter_width_bar  > (double)C.FilterWidth_bar)      {C.FilterWidth_bar      = (MyFloat)accum.filter_width_bar;}
        if(accum.max_dist_for_grad > (double)C.MaxDistance_for_grad) {C.MaxDistance_for_grad = (MyFloat)accum.max_dist_for_grad;}
    });
}


double DiffFilterSpec::symmetric_neighbor_radius_scale()
{
    return nlr_host_all_ptr()->TurbDynamicDiffFac;
}

/* ============================================================================
 * DynDiffSpec host hooks.
 * ========================================================================== */

/* is_active — legacy dynamic_diff_calc filter (gas + massive; NO TimeBin
 * check — distinct from DiffFilterSpec; see dynamic_diffusion.cc:133). */
bool DynDiffSpec::is_active(int i)
{
    if (P[i].Type != 0) return false;
    if (P[i].Mass <= 0) return false;
    return true;
}

double DynDiffSpec::search_radius(const neighbor_loop_args& args,
                                  int /*active_slot*/, int i)
{
    return nlr_host_all_ptr()->TurbDynamicDiffFac * (double)args.P[i].KernelRadius;
}

DynDiffSpec::CallScalars
DynDiffSpec::populate_call_scalars(const neighbor_loop_args& args)
{
    CallScalars s;
    s.common            = nlr_common_scalars_from_all();
    s.turb_dyn_diff_fac = nlr_host_all_ptr()->TurbDynamicDiffFac;
    s.dynamic_iteration = static_cast<const Aux*>(args.aux)->dynamic_iteration;
    return s;
}

/* apply_active_writeback — scatter into the caller's DynamicDiffDataPasser.
 * dynamic_fac[/_const] every iteration; the iter-0-only block gated on
 * aux->dynamic_iteration. Matches dynamic_diffusion.cc:184-210. */
void DynDiffSpec::apply_active_writeback(const neighbor_loop_args& args,
                                         int /*active_slot*/, int i,
                                         const AccumData& accum)
{
    Aux* aux = static_cast<Aux*>(args.aux);
    struct temporary_data_dyndiff& d = aux->dddp[i];

    for (int k = 0; k < 3; k++) {
        for (int v = 0; v < 3; v++) {
            d.dynamic_fac[k][v]       += (MyDouble)accum.dynamic_fac[k][v];
#ifdef OUTPUT_TURB_DIFF_DYNAMIC_ERROR
            d.dynamic_fac_const[k][v] += (MyDouble)accum.dynamic_fac_const[k][v];
#endif
        }
    }

    if (aux->dynamic_iteration == 0) {
        if (accum.filter_width_hat > (double)d.FilterWidth_hat)
            d.FilterWidth_hat = (MyFloat)accum.filter_width_hat;
        d.Dynamic_numerator_hat   += (MyDouble)accum.dynamic_numerator_hat;
        d.Dynamic_denominator_hat += (MyDouble)accum.dynamic_denominator_hat;
        for (int k = 0; k < 3; k++) {
            if (accum.maxima_velocity_hat[k] > d.Maxima.Velocity_hat[k])
                d.Maxima.Velocity_hat[k] = accum.maxima_velocity_hat[k];
            if (accum.minima_velocity_hat[k] < d.Minima.Velocity_hat[k])
                d.Minima.Velocity_hat[k] = accum.minima_velocity_hat[k];
            for (int v = 0; v < 3; v++) {
                d.ProductVelocity_hat[k][v] += (MyDouble)accum.product_velocity_hat[k][v];
                d.GradVelocity_hat[k][v]    += (MyDouble)accum.grad_velocity_hat[k][v];
            }
        }
    }
}

bool DynDiffSpec::device_writeback_enabled(const neighbor_loop_args& args, int num_active)
{
    const Aux *aux = static_cast<const Aux *>(args.aux);
    return (!gizmo_gpu_default_space_is_host()
            && num_active > 0
            && aux != nullptr
            && aux->dddp != nullptr
            && aux->dddp_on_shared != 0
            && gizmo_particle_storage_is_device_resident());
}

void DynDiffSpec::apply_active_writeback_device(const neighbor_loop_args& args,
                                                const int *d_active_chunk,
                                                int /*chunk_offset*/,
                                                int chunk_count,
                                                const AccumData *d_accums,
                                                struct particle_data * /*P_canon*/,
                                                struct gas_cell_data * /*CellP_canon*/)
{
    const Aux *aux = static_cast<const Aux *>(args.aux);
    if(!aux || !aux->dddp || chunk_count <= 0) {return;}
    struct temporary_data_dyndiff *dddp_d = aux->dddp;
    const int dyn_iter = aux->dynamic_iteration;
    GIZMO_GPU_ENSURE_ALL_FRESH();
    Kokkos::parallel_for("dyndiff_dev_wb", chunk_count, KOKKOS_LAMBDA(const int kk) {
        const int i = d_active_chunk[kk];
        const AccumData &accum = d_accums[kk];
        struct temporary_data_dyndiff &d = dddp_d[i];
        for(int k = 0; k < 3; k++) {
            for(int v = 0; v < 3; v++) {
                d.dynamic_fac[k][v] += (MyDouble)accum.dynamic_fac[k][v];
#ifdef OUTPUT_TURB_DIFF_DYNAMIC_ERROR
                d.dynamic_fac_const[k][v] += (MyDouble)accum.dynamic_fac_const[k][v];
#endif
            }
        }
        if(dyn_iter == 0) {
            if(accum.filter_width_hat > (double)d.FilterWidth_hat) {d.FilterWidth_hat = (MyFloat)accum.filter_width_hat;}
            d.Dynamic_numerator_hat   += (MyDouble)accum.dynamic_numerator_hat;
            d.Dynamic_denominator_hat += (MyDouble)accum.dynamic_denominator_hat;
            for(int k = 0; k < 3; k++) {
                if(accum.maxima_velocity_hat[k] > d.Maxima.Velocity_hat[k]) {d.Maxima.Velocity_hat[k] = accum.maxima_velocity_hat[k];}
                if(accum.minima_velocity_hat[k] < d.Minima.Velocity_hat[k]) {d.Minima.Velocity_hat[k] = accum.minima_velocity_hat[k];}
                for(int v = 0; v < 3; v++) {
                    d.ProductVelocity_hat[k][v] += (MyDouble)accum.product_velocity_hat[k][v];
                    d.GradVelocity_hat[k][v]    += (MyDouble)accum.grad_velocity_hat[k][v];
                }
            }
        }
    });
}


double DynDiffSpec::symmetric_neighbor_radius_scale()
{
    return nlr_host_all_ptr()->TurbDynamicDiffFac;
}

/* ============================================================================
 * Toplevels.
 * ========================================================================== */

/* Runs inside the corridor span, between cellcorrections and the gradients, so
 * it consumes the corridor's shared topology on the same ownership contract as
 * the other consumers. Rows are exact: is_active is the corridor's own row
 * predicate. Reach matches DynDiff's — TurbDynamicDiffFac * h on both sides,
 * with the pair kernel's distance test discarding anything the corridor is
 * over-inclusive about when the factor is below one.
 *
 * Ghost values: the only routine between the corridor's import and this loop is
 * cellcorrections, and it rewrites owner-side Density, which this pair kernel
 * reads on neighbours. So under volume corrections the ghost copies must be
 * resynced first; with volume corrections compiled out nothing has dirtied them
 * and the corridor's import is still current. VelPred, the other field of
 * interest here, is written by feedback above the corridor and so is already
 * current in that import. */
void difffilter_vel_calc_gpu_toplevel(void)
{
#ifdef HYDRO_VOLUME_CORRECTIONS
    if (gizmo_hydro_corridor_external_csr() != nullptr) {
        gizmo_hydro_corridor_refresh_ghost_values("pre_diff_vel");
    }
#endif
    const nlr_external_csr       *corridor_csr  = gizmo_hydro_corridor_external_csr();
    const GizmoHydroCorridorMode  corridor_mode = gizmo_hydro_corridor_get_mode();

    int *active_list_local = nullptr;   /* allocated by nlr_build_active_list in the fallback only */
    int  num_active = 0;

    DiffFilterSpec::Aux aux;   /* unused — DiffFilter scatters straight to CellP */
    neighbor_loop_args args = nlr_default_args();
    args.aux = &aux;

    if (corridor_csr != nullptr) {
        /* Mode A external-CSR path. The row list belongs to the corridor and
         * outlives this call; do NOT free it here. */
        args.active_list       = corridor_csr->active_indices;
        args.num_active        = corridor_csr->num_active;
        args.external_csr      = corridor_csr;
        args.dispatch_override = NlrForceMode::A;
    } else {
        /* Mode B (request-driven, no corridor CSR): build the list here. */
        if (!nlr_build_active_list(DiffFilterSpec::is_active,
                                   &active_list_local, &num_active,
                                   "difffilter_active_list")) {
            return;   /* no active gas anywhere this step */
        }
        /* Mode A always publishes a corridor view when there is active gas, so
         * reaching here in Mode A is a corridor sequencing bug — fail loudly
         * rather than quietly rebuilding a second topology. */
        if (corridor_mode == GizmoHydroCorridorMode::MODE_A) {
            printf("FATAL: difffilter_vel_calc_gpu_toplevel in Mode A with active gas but no published corridor CSR on task %d.\n", ThisTask);
            fflush(stdout);
            endrun(7318);
        }
        args.active_list = active_list_local;
        args.num_active  = num_active;
        if (corridor_mode == GizmoHydroCorridorMode::MODE_B) {
            args.dispatch_override = NlrForceMode::B;
        }
    }

    run_neighbor_loop<DiffFilterSpec>(args);

    if (active_list_local) nlr_free_active_list(active_list_local);
}

/* This loop runs between the gradient and hydro-force consumers, so the
 * corridor's symmetric gas topology is already built and still live. Consuming
 * it, rather than importing a private ghost pool, is what keeps this loop from
 * tearing the corridor's pool and forcing it to re-import before hydro_force.
 *
 * Rows are exact, not a superset: DynDiffSpec::is_active is Type==0 && Mass>0
 * over ActiveParticleList, character-identical to the predicate the corridor
 * builds its list from, so no per-row gate is needed here.
 *
 * Ghost VALUES must be current, not just the topology, and this loop needs its
 * OWN refresh point: the pair kernel reads j-side Velocity_hat, and
 * hydro_gradient_calc overwrites owner-side Velocity_hat (gradients_loop.cc,
 * Velocity_hat = Velocity_bar * smoothInv) AFTER the corridor's pre-gradients
 * refresh has already run. Consuming the corridor pool without refreshing here
 * would therefore read pre-gradient values on every ghost. Refresh once, at the
 * first iteration: the j-side fields this loop reads are then frozen for the
 * rest of the sequence, because the host work between iterations writes only
 * the Dynamic_, TD_ and Kappa_Conduction fields and this Spec's own writeback
 * targets the caller's passer rather than CellP. The refresh takes the
 * value-only fast path (no intervening loop tears the pool between gradients
 * and here), so it costs no import; a corridor import count above one per step
 * would mean it fell through to the rebuild path. It may republish, so the CSR
 * view is fetched after it, never cached across it.
 *
 * Reach is exact where it matters and safe where it is not. The corridor sizes
 * its import and its symmetric list with DMAX(1, TurbDynamicDiffFac), while
 * this loop searches TurbDynamicDiffFac * h. For fac >= 1 the two agree. For
 * fac < 1 the corridor is over-inclusive, which is harmless because the pair
 * kernel applies its own distance test -- r2 >= h_i^2 && r2 >= h_j^2 with both
 * radii scaled by turb_dyn_diff_fac -- and discards the extra neighbors. */
/* ============================================================================
 * GPU / OpenMP preloop, passer allocator, init, and post-loop Smagorinsky solve
 * for TURB_DIFF_DYNAMIC (zero new source files; lives here in GPU_OBJS TU).
 * ========================================================================== */

static KOKKOS_INLINE_FUNCTION void dynamicdiff_init_one(
    int i, const struct particle_data *kp, const struct gas_cell_data *kc,
    struct temporary_data_dyndiff *dddp, double smoothInv)
{
    if(kp[i].Type != 0) {return;}
    struct temporary_data_dyndiff &d = dddp[i];
    d = temporary_data_dyndiff{};
    const double fw2 = (double)kc[i].FilterWidth_bar * (double)kc[i].FilterWidth_bar;
    const double prefactor = (double)kc[i].TD_DynDiffCoeff * fw2 * (double)kc[i].MagShear_bar * smoothInv;
#ifdef OUTPUT_TURB_DIFF_DYNAMIC_ERROR
    const double prefactor_error = fw2 * (double)kc[i].MagShear_bar * smoothInv;
#endif
    d.Dynamic_numerator_hat   = (double)kc[i].Dynamic_numerator   * smoothInv;
    d.Dynamic_denominator_hat = (double)kc[i].Dynamic_denominator * smoothInv;
    for(int j = 0; j < 3; j++) {
        for(int k = 0; k < 3; k++) {
            d.dynamic_fac[j][k] = prefactor * (double)kc[i].VelShear_bar[j][k];
            d.ProductVelocity_hat[j][k] = (double)kc[i].Velocity_bar[j] * (double)kc[i].Velocity_bar[k] * smoothInv;
#ifdef OUTPUT_TURB_DIFF_DYNAMIC_ERROR
            d.dynamic_fac_const[j][k] = prefactor_error * (double)kc[i].VelShear_bar[j][k];
#endif
        }
    }
}

static KOKKOS_INLINE_FUNCTION void dynamicdiff_postloop_one(
    int i, int dynamic_iteration,
    const struct particle_data *kp, struct gas_cell_data *kc,
    struct temporary_data_dyndiff *dddp, double smoothInv)
{
    if(kp[i].Type != 0) {return;}
#ifdef GALSF_SUBGRID_WINDS
    if(kc[i].DelayTime > 0) {return;}
#endif
    struct gas_cell_data &C = kc[i];
    struct temporary_data_dyndiff &D = dddp[i];

    double VelShear_hat[3][3];
    double leonardTensor[3][3];
    double dynamic_denominator = 0.0;
    double trace = 0.0, trace_dynamic_fac = 0.0;
    C.Dynamic_numerator = 0;
    C.Dynamic_denominator = 0;
#ifdef OUTPUT_TURB_DIFF_DYNAMIC_ERROR
    C.TD_DynDiffCoeff_error = 0;
    C.TD_DynDiffCoeff_error_default = 0;
    double trace_dynamic_fac_const = 0.0;
#endif

    if(dynamic_iteration == 0) {
        double stol = 0.0;
        double h_lim = DMAX((double)kp[i].KernelRadius, (double)C.MaxDistance_for_grad);
        double a_limiter = 0.25;
        if(C.ConditionNumber > 100) {
            a_limiter = 2.0 * DMIN(0.5, 0.25 + 0.25 * ((double)C.ConditionNumber - 100.0) / 100.0);
        }
#if (SLOPE_LIMITER_TOLERANCE > 1)
        h_lim = (double)kp[i].KernelRadius;
        a_limiter *= 0.5;
        stol = 0.125;
#endif
        for(int k = 0; k < 3; k++) {
            Vec3<MyDouble> gv{D.GradVelocity_hat[k][0], D.GradVelocity_hat[k][1], D.GradVelocity_hat[k][2]};
            construct_gradient_impl(gv, (double)C.ConditionNumber, (double)C.Density, (double)kp[i].DrkernNgbFactor, C.NV_T);
            local_slopelimiter_impl(gv, D.Maxima.Velocity_hat[k], D.Minima.Velocity_hat[k], a_limiter, h_lim, stol, 0, 0, 0);
            D.GradVelocity_hat[k][0] = gv[0];
            D.GradVelocity_hat[k][1] = gv[1];
            D.GradVelocity_hat[k][2] = gv[2];
        }
    }

    {
        const double shearfac_max = 0.5 * sqrt(C.Velocity_hat.norm_sq()) / (double)C.h_turb;
        for(int k = 0; k < 3; k++) {
            for(int v = 0; v < 3; v++) {
                double s_kv = 0.5 * ((double)D.GradVelocity_hat[k][v] + (double)D.GradVelocity_hat[v][k]);
                if(s_kv < 0.0) {s_kv = DMAX(s_kv, -shearfac_max);}
                else           {s_kv = DMIN(s_kv,  shearfac_max);}
                VelShear_hat[k][v] = s_kv;
                if(k == v) {trace += s_kv;}
            }
        }
        if(trace != 0.0 && NUMDIMS > 1) {
            for(int k = 0; k < NUMDIMS; k++) {VelShear_hat[k][k] -= (1.0 / NUMDIMS) * trace;}
        }
    }

    trace = 0.0;
    for(int k = 0; k < 3; k++) {
        for(int v = 0; v < 3; v++) {
            dynamic_denominator += VelShear_hat[k][v] * VelShear_hat[k][v];
            leonardTensor[k][v] = All.TurbDynamicDiffSmoothing * (double)D.ProductVelocity_hat[k][v]
                                - (double)C.Velocity_hat[k] * (double)C.Velocity_hat[v];
            if(k == v) {
                trace += leonardTensor[k][k];
                trace_dynamic_fac += (double)D.dynamic_fac[k][k];
#ifdef OUTPUT_TURB_DIFF_DYNAMIC_ERROR
                trace_dynamic_fac_const += (double)D.dynamic_fac_const[k][k];
#endif
            }
        }
    }
    const double shear_factor = sqrt(2.0 * dynamic_denominator);

    if(trace != 0.0 && NUMDIMS > 1) {
        for(int u = 0; u < NUMDIMS; u++) {
            if(trace != 0.0)             {leonardTensor[u][u]       -= (1.0 / NUMDIMS) * trace;}
            if(trace_dynamic_fac != 0.0) {D.dynamic_fac[u][u]       -= (1.0 / NUMDIMS) * trace_dynamic_fac;}
#ifdef OUTPUT_TURB_DIFF_DYNAMIC_ERROR
            if(trace_dynamic_fac_const != 0.0) {D.dynamic_fac_const[u][u] -= (1.0 / NUMDIMS) * trace_dynamic_fac_const;}
#endif
        }
    }

    double dyn_num = 0.0;
    for(int k = 0; k < 3; k++) {
        for(int v = 0; v < 3; v++) {
            dyn_num += (leonardTensor[k][v] - 2.0 * All.TurbDynamicDiffSmoothing * (double)D.dynamic_fac[k][v]) * VelShear_hat[k][v];
        }
    }
    C.Dynamic_numerator = dyn_num;
    C.Dynamic_denominator = (double)D.FilterWidth_hat * (double)D.FilterWidth_hat * shear_factor * dynamic_denominator;

    double td_dyn = 0.0;
    if(D.Dynamic_denominator_hat != 0) {
        td_dyn = -0.5 * (double)D.Dynamic_numerator_hat / (double)D.Dynamic_denominator_hat;
    }
    td_dyn = DMIN(DMAX(0.0, td_dyn), All.TurbDynamicDiffMax);
    C.TD_DynDiffCoeff = td_dyn;

#ifdef OUTPUT_TURB_DIFF_DYNAMIC_ERROR
    {
        double error[3][3], defaultError[3][3];
        double trace_error = 0.0, trace_defaultError = 0.0, leonardTensorMag = 0.0;
        const double fw_hat2 = (double)D.FilterWidth_hat * (double)D.FilterWidth_hat;
        for(int k = 0; k < 3; k++) {
            for(int v = 0; v < 3; v++) {
                error[k][v] = leonardTensor[k][v] - (-2.0 * (double)C.TD_DynDiffCoeff * fw_hat2 * shear_factor * VelShear_hat[k][v]
                              + 2.0 * All.TurbDynamicDiffSmoothing * (double)D.dynamic_fac[k][v]);
                defaultError[k][v] = leonardTensor[k][v] - (-2.0 * 0.05 * fw_hat2 * shear_factor * VelShear_hat[k][v]
                                     + 2.0 * All.TurbDynamicDiffSmoothing * 0.05 * (double)D.dynamic_fac_const[k][v]);
                leonardTensorMag += leonardTensor[k][v] * leonardTensor[k][v];
                if(k == v) {
                    trace_error += error[k][k];
                    trace_defaultError += defaultError[k][k];
                }
            }
        }
        if(NUMDIMS > 1) {
            for(int u = 0; u < 3; u++) {
                error[u][u]        -= (1.0 / NUMDIMS) * trace_error;
                defaultError[u][u] -= (1.0 / NUMDIMS) * trace_defaultError;
            }
        }
        double err_sum = 0.0, def_err_sum = 0.0;
        for(int k = 0; k < 3; k++) {
            for(int v = 0; v < 3; v++) {
                if(k != v) {
                    err_sum     += error[k][v] * error[k][v];
                    def_err_sum += defaultError[k][v] * defaultError[k][v];
                }
            }
        }
        C.TD_DynDiffCoeff_error         = sqrt(err_sum / leonardTensorMag);
        C.TD_DynDiffCoeff_error_default = sqrt(def_err_sum / leonardTensorMag);
    }
#endif

    C.TD_DiffCoeff = All.TurbDiffusion_Coefficient * (double)C.TD_DynDiffCoeff
                   * ((double)C.h_turb * (double)C.h_turb * All.cf_atime * All.cf_atime)
                   * ((double)C.MagShear * All.cf_a2inv);
#ifdef TURB_DIFF_ENERGY
    C.Kappa_Conduction = All.ConductionCoeff * (double)C.TD_DiffCoeff * (double)C.Density * All.cf_a3inv;
#endif
#ifdef TURB_DIFF_VELOCITY
    C.Eta_ShearViscosity = All.ShearViscosityCoeff * (double)C.TD_DiffCoeff * (double)C.Density * All.cf_a3inv;
    C.Zeta_BulkViscosity = All.BulkViscosityCoeff  * (double)C.TD_DiffCoeff * (double)C.Density * All.cf_a3inv;
#endif

    const double prefactor = (double)C.TD_DynDiffCoeff * (double)C.FilterWidth_bar * (double)C.FilterWidth_bar * (double)C.MagShear_bar * smoothInv;
    for(int k = 0; k < 3; k++) {
        for(int v = 0; v < 3; v++) {
            D.dynamic_fac[k][v] = prefactor * (double)C.VelShear_bar[k][v];
        }
    }
}

void difffilter_vel_preloop_gpu_or_omp(void)
{
    const int n_act = (int) ActiveParticleList.size();
    if(n_act <= 0) {return;}
    const double smoothInv = 1.0 / All.TurbDynamicDiffSmoothing;
    if(!gizmo_gpu_default_space_is_host() &&
       gizmo_particle_storage_is_device_resident() &&
       gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, (long long) n_act))
    {
        int *d_act = (int *) gizmo_gpu_alloc_device((size_t) n_act * sizeof(int), "difffilter_preloop_act");
        if(d_act) {
            try {
                GIZMO_GPU_ENSURE_ALL_FRESH();
                gizmo_gpu_copy_to_device(d_act, ActiveParticleList.data(), (size_t) n_act * sizeof(int));
                const struct particle_data *kp = P;
                struct gas_cell_data *kc = CellP;
                const int *kact = d_act;
                gizmo_gpu_kernel_launch("difffilter_preloop", n_act, KOKKOS_LAMBDA(const int kk) {
                    const int i = kact[kk];
                    if(kp[i].Type == 0) {
                        kc[i].Norm_hat = 0;
                        kc[i].h_turb = kp[i].Get_Particle_Size();
                        kc[i].FilterWidth_bar = 0;
                        kc[i].MaxDistance_for_grad = 0;
                        kc[i].Velocity_bar = kc[i].VelPred * smoothInv;
                    }
                });
                gizmo_gpu_free_device(d_act);
                gpu_particles_arena_invalidate();
                return;
            } catch(...) {
                try {
                    Kokkos::fence();
                } catch(...) {
                    gizmo_fatal_hard_exit_reviewed(7715, "difffilter_preloop: recovery fence failed",
                                                   __FILE__, __LINE__, __FUNCTION__);
                }
                gizmo_request_controlled_stop(7715, "difffilter_preloop: device launch failed",
                                              __FILE__, __LINE__, __FUNCTION__);
                gizmo_gpu_free_device_unfenced(d_act);
                return;
            }
        }
    }
    const int *act = ActiveParticleList.data();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_act))
#endif
    for(int kk = 0; kk < n_act; kk++) {
        const int i = act[kk];
        if(P[i].Type == 0) {
            CellP[i].Norm_hat = 0;
            CellP[i].h_turb = P[i].Get_Particle_Size();
            CellP[i].FilterWidth_bar = 0;
            CellP[i].MaxDistance_for_grad = 0;
            CellP[i].Velocity_bar = CellP[i].VelPred / All.TurbDynamicDiffSmoothing;
        }
    }
}

struct temporary_data_dyndiff *dynamicdiff_alloc_passer(int n_gas, int *on_shared_out)
{
    const size_t cnt = (n_gas > 0) ? (size_t) n_gas : 1ULL;
    const size_t bytes = cnt * sizeof(struct temporary_data_dyndiff);
    if(on_shared_out) {*on_shared_out = 0;}
    if(!gizmo_gpu_default_space_is_host() &&
       gizmo_particle_storage_is_device_resident() &&
       gizmo_device_has_room(bytes, 0.5))
    {
        struct temporary_data_dyndiff *p = (struct temporary_data_dyndiff *) gizmo_gpu_alloc_shared(bytes, "DynamicDiffDataPasser");
        if(p) {
            gizmo_gpu_place_shared_device(p, bytes, "DynamicDiffDataPasser");
            if(on_shared_out) {*on_shared_out = 1;}
            return p;
        }
    }
    return (struct temporary_data_dyndiff *) mymalloc("DynamicDiffDataPasser", bytes);
}

void dynamicdiff_free_passer(struct temporary_data_dyndiff *ptr, int on_shared)
{
    if(!ptr) {return;}
    if(on_shared) {
        gizmo_gpu_free_shared(ptr);
    } else {
        myfree(ptr);
    }
}

void dynamicdiff_init_passer_gpu_or_omp(struct temporary_data_dyndiff *dddp, int dddp_on_shared)
{
    const int n_act = (int) ActiveParticleList.size();
    if(n_act <= 0 || !dddp) {return;}
    const double smoothInv = 1.0 / All.TurbDynamicDiffSmoothing;
    if(dddp_on_shared &&
       !gizmo_gpu_default_space_is_host() &&
       gizmo_particle_storage_is_device_resident() &&
       gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, (long long) n_act))
    {
        int *d_act = (int *) gizmo_gpu_alloc_device((size_t) n_act * sizeof(int), "dyndiff_init_act");
        if(d_act) {
            try {
                GIZMO_GPU_ENSURE_ALL_FRESH();
                gizmo_gpu_copy_to_device(d_act, ActiveParticleList.data(), (size_t) n_act * sizeof(int));
                const struct particle_data *kp = P;
                const struct gas_cell_data *kc = CellP;
                const int *kact = d_act;
                gizmo_gpu_kernel_launch("dyndiff_init_passer", n_act, KOKKOS_LAMBDA(const int kk) {
                    dynamicdiff_init_one(kact[kk], kp, kc, dddp, smoothInv);
                });
                gizmo_gpu_free_device(d_act);
                return;
            } catch(...) {
                try {
                    Kokkos::fence();
                } catch(...) {
                    gizmo_fatal_hard_exit_reviewed(7715, "dyndiff_init_passer: recovery fence failed",
                                                   __FILE__, __LINE__, __FUNCTION__);
                }
                gizmo_request_controlled_stop(7715, "dyndiff_init_passer: device launch failed",
                                              __FILE__, __LINE__, __FUNCTION__);
                gizmo_gpu_free_device_unfenced(d_act);
                return;
            }
        }
    }
    const int *act = ActiveParticleList.data();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_act))
#endif
    for(int kk = 0; kk < n_act; kk++) {
        dynamicdiff_init_one(act[kk], P, CellP, dddp, smoothInv);
    }
}

void dynamicdiff_postloop_solve_gpu_or_omp(int dynamic_iteration,
                                           struct temporary_data_dyndiff *dddp,
                                           int dddp_on_shared)
{
    const int n_act = (int) ActiveParticleList.size();
    if(n_act <= 0 || !dddp || gizmo_controlled_stop_local_reason() != NULL) {return;}
    const double smoothInv = 1.0 / All.TurbDynamicDiffSmoothing;
    if(dddp_on_shared &&
       !gizmo_gpu_default_space_is_host() &&
       gizmo_particle_storage_is_device_resident() &&
       gizmo_gpu_offload_takes(GPU_OFFLOAD_PARTICLE_LOOP, (long long) n_act))
    {
        int *d_act = (int *) gizmo_gpu_alloc_device((size_t) n_act * sizeof(int), "dyndiff_post_act");
        if(d_act) {
            try {
                GIZMO_GPU_ENSURE_ALL_FRESH();
                gizmo_gpu_copy_to_device(d_act, ActiveParticleList.data(), (size_t) n_act * sizeof(int));
                const struct particle_data *kp = P;
                struct gas_cell_data *kc = CellP;
                const int *kact = d_act;
                const int iter = dynamic_iteration;
                gizmo_gpu_kernel_launch("dyndiff_postloop_solve", n_act, KOKKOS_LAMBDA(const int kk) {
                    dynamicdiff_postloop_one(kact[kk], iter, kp, kc, dddp, smoothInv);
                });
                gizmo_gpu_free_device(d_act);
                gpu_particles_arena_invalidate();
                return;
            } catch(...) {
                try {
                    Kokkos::fence();
                } catch(...) {
                    gizmo_fatal_hard_exit_reviewed(7715, "dyndiff_postloop_solve: recovery fence failed",
                                                   __FILE__, __LINE__, __FUNCTION__);
                }
                gizmo_request_controlled_stop(7715, "dyndiff_postloop_solve: device launch failed",
                                              __FILE__, __LINE__, __FUNCTION__);
                gizmo_gpu_free_device_unfenced(d_act);
                return;
            }
        }
    }
    const int *act = ActiveParticleList.data();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_PARTICLE_LOOP, n_act))
#endif
    for(int kk = 0; kk < n_act; kk++) {
        dynamicdiff_postloop_one(act[kk], dynamic_iteration, P, CellP, dddp, smoothInv);
    }
}

void dynamicdiff_gpu_toplevel(int dynamic_iteration,
                              struct temporary_data_dyndiff *dddp,
                              int dddp_on_shared)
{
    if (dynamic_iteration == 0 && gizmo_hydro_corridor_external_csr() != nullptr) {
        gizmo_hydro_corridor_refresh_ghost_values("pre_dyndiff");
    }
    const nlr_external_csr       *corridor_csr  = gizmo_hydro_corridor_external_csr();
    const GizmoHydroCorridorMode  corridor_mode = gizmo_hydro_corridor_get_mode();

    int *active_list_local = nullptr;   /* allocated by nlr_build_active_list in the fallback only */
    int  num_active = 0;

    DynDiffSpec::Aux aux;
    aux.dddp              = dddp;
    aux.dynamic_iteration = dynamic_iteration;
    aux.dddp_on_shared    = dddp_on_shared;

    neighbor_loop_args args = nlr_default_args();
    args.aux = &aux;

    if (corridor_csr != nullptr) {
        /* Mode A external-CSR path. The row list belongs to the corridor and
         * outlives this call; do NOT free it here. */
        args.active_list       = corridor_csr->active_indices;
        args.num_active        = corridor_csr->num_active;
        args.external_csr      = corridor_csr;
        args.dispatch_override = NlrForceMode::A;
    } else {
        /* Mode B (request-driven, no corridor CSR): build the list here. */
        if (!nlr_build_active_list(DynDiffSpec::is_active,
                                   &active_list_local, &num_active,
                                   "dyndiff_active_list")) {
            return;   /* no active gas anywhere this step */
        }
        /* Mode A always publishes a corridor view when there is active gas, so
         * reaching here in Mode A is a corridor sequencing bug — fail loudly
         * rather than quietly rebuilding a second topology. */
        if (corridor_mode == GizmoHydroCorridorMode::MODE_A) {
            printf("FATAL: dynamicdiff_gpu_toplevel in Mode A with active gas but no published corridor CSR on task %d.\n", ThisTask);
            fflush(stdout);
            endrun(7317);
        }
        args.active_list = active_list_local;
        args.num_active  = num_active;
        if (corridor_mode == GizmoHydroCorridorMode::MODE_B) {
            args.dispatch_override = NlrForceMode::B;
        }
    }

    run_neighbor_loop<DynDiffSpec>(args);

    if (active_list_local) nlr_free_active_list(active_list_local);
}

#endif /* TURB_DIFF_DYNAMIC */
