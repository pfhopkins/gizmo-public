/* Surface-reconstruction shock finder for CR injection (model 2).
 *
 * The detector follows the reconstruction in Boess et al. (2026): converging
 * candidate cells define n=-grad(P)/|grad(P)|, primaries are selected by a
 * directional non-maximum suppression, and upstream/downstream states are
 * obtained with bounded walks on the gas-neighbour graph. The shock phase
 * asks authoritative owners for each frontier row using the shared request
 * transport. The hydro corridor retains its ordinary halo. */

#include <algorithm>
#include <climits>
#include <cmath>
#include <tuple>
#include <type_traits>

#include "../declarations/allvars.h"
#include "../core/proto.h"
#include "../core/timestep_functions.h"
#include "../core/drift_particle_functions.h"
#include "../mesh/neighbor_list.h"
#include "../mesh/ghost_symlist_lifecycle.h"
#include "hydro_corridor.h"
#include "../mesh/mode_b_local_walker.h"
#include "../mesh/mode_b_p2p_transport.h"
#include "../mesh/ghost_exchange_spec.h"
#include "cr_shock_finder.h"

#if defined(CRFLUID_INJECTION_AT_SHOCKS) && ((CRFLUID_INJECTION_AT_SHOCKS) == 2)

namespace {

#if !defined(MAGNETIC) && !defined(EOS_GAMMA_VARIABLE) && !defined(EOS_TILLOTSON) && !defined(EOS_ELASTIC) && !defined(EOS_HELMHOLTZ) && !defined(EOS_ANEOS) && \
    !defined(EOS_TRUELOVE_PRESSURE) && !defined(TRUELOVE_CRITERION_PRESSURE) && !defined(RT_RADPRESSURE_IN_HYDRO) && !defined(GALSF_EFFECTIVE_EQS) && \
    !defined(EOS_GMC_BAROTROPIC) && !defined(EOS_MHD_CORE_BAROTROPIC) && !defined(EOS_ENFORCE_ADIABAT) && !defined(COSMIC_RAY_SUBGRID_LEBRON)
#define CR_SHOCK_IDEAL_THERMAL_GAS
#endif

constexpr double shock_mach_min = 1.3;
#if defined(CR_SHOCK_IDEAL_THERMAL_GAS) && !defined(COOLING)
constexpr double shock_compression_min = 0.55;
#else
constexpr double shock_compression_min = 1.3;
#endif
constexpr double jump_min = 1.05;
constexpr double cone_cos = 0.86602540378443864676; /* cos(30 degrees) */
constexpr int max_walk_steps = 5;
constexpr double cr_efficiency = 0.1;

struct shock_candidate {
    Vec3<double> normal;
    double compression;
    bool valid;
};

enum class ShockPositionStatus { Removed, Ready, Invalid };

static ShockPositionStatus shock_position(int i, const DriftKickTableView& tables, Vec3<double> &position)
{
    bool alive;
    if(!predict_neighbor_position(i, P, CellP, All.Ti_Current, tables, position, alive)) {
        return ShockPositionStatus::Invalid;
    }
    return alive ? ShockPositionStatus::Ready : ShockPositionStatus::Removed;
}

static shock_candidate classify_cell(const particle_data &particle, const gas_cell_data &cell)
{
    shock_candidate c = {{}, 0., false};
    if(!cr_shock_gas_state(particle, cell)) {return c;}

    const Vec3<double> grad_p = cell.Gradients.Pressure;
    const double grad_p2 = grad_p.norm_sq();
    const Vec3<double> grad_rho = cell.Gradients.Density;
    double div_v = cell.Gradients.Velocity.trace() * All.cf_a2inv;
    if(All.ComovingIntegrationOn) {div_v += NUMDIMS * All.cf_hubble_a;}
    const double cs = cell.effective_soundspeed();
    const double h_phys = particle.KernelRadius * All.cf_atime;
    if(!(grad_p2 > 0.) || !std::isfinite(grad_p2) || !(cs > 0.) || !(h_phys > 0.) || !(div_v < 0.)) {return c;}
    const double aligned_gradient = dot(grad_p, grad_rho);
    if(!(aligned_gradient > 0.) || !std::isfinite(aligned_gradient)) {return c;}
    const double compression_estimate = (-div_v) * h_phys / cs;
    if(!(compression_estimate >= shock_compression_min) || !std::isfinite(compression_estimate)) {return c;}

    c.normal = grad_p * (-1. / sqrt(grad_p2)); /* toward the upstream state */
    c.compression = -div_v;
    c.valid = true;
    return c;
}

static double cr_pressure_and_gamma(const particle_data &particle, const gas_cell_data &cell, double *gamma_cr)
{
    double pressure = 0., pressure_gamma = 0.;
    if(particle.Mass <= 0 || cell.Density <= 0) {*gamma_cr = 4./3.; return 0.;}
    for(int k = 0; k < N_CR_PARTICLE_BINS; k++) {
        const double pk = (GAMMA_COSMICRAY(k)-1.) * cell.CosmicRayEnergyPred[k] * cell.Density / particle.Mass;
        if(pk > 0.) {pressure += pk; pressure_gamma += pk * GAMMA_COSMICRAY(k);}
    }
    *gamma_cr = pressure > 0. ? pressure_gamma / pressure : 4./3.;
    return pressure;
}

static double scattering_wave_pressure(const gas_cell_data &cell)
{
#ifdef CRFLUID_EVOLVE_SCATTERINGWAVES
    double pressure = 0.;
    for(int k = 0; k < N_CR_PARTICLE_BINS; k++) {
        pressure += (1.5-1.) * cell.Density
                  * cell.cr_scattering_wave_specific_energy(k);
    }
    return DMAX(pressure, 0.);
#else
    return 0.;
#endif
}

/* Owned particles answer exact shock queries without growing the hydro halo.
 * A node walk may refresh the tree, but particle positions are predicted
 * read-only and selected neighbor data come only from authoritative owners. */
struct OwnerIdentity {
    decltype(P[0].ID) id;
    decltype(P[0].ID_child_number) child;
    decltype(P[0].ID_generation) generation;
    auto order() const {return std::tie(id, child, generation);}
};
static OwnerIdentity owner_identity(int i)
{
    return {P[i].ID, P[i].ID_child_number, P[i].ID_generation};
}
struct OwnerKey {
    OwnerIdentity identity;
    int rank, index;
};
struct ShockEndpoint {
    Vec3<double> pos, velocity;
    double pressure, density, gas_gamma, cr_gamma, p_cr, p_wave, sound;
#ifdef COOLING
    double thermal_energy;
#endif
#ifdef MAGNETIC
    Vec3<double> bfield;
#endif
    bool valid;
};
struct OwnerQuery {
    Vec3<double> pos, normal;
    double h, compression;
    OwnerKey seed, frontier;
    int slot, request, count, nodes[NODELISTLENGTH];
#ifdef HYDRO_MULTIFLUID
    decltype(P[0].FluidType) fluid;
#endif
};
struct OwnerRay {
    OwnerKey key;
    ShockEndpoint endpoint;
    Vec3<double> pos;
    double h, score;
    bool valid, candidate;
};
struct OwnerReply {
    OwnerRay rays[2]{};
    bool suppress = false;
};
static_assert(std::is_trivially_copyable<OwnerQuery>::value, "owner queries are sent as bytes");
static_assert(std::is_trivially_copyable<OwnerReply>::value, "owner replies are sent as bytes");

static bool ray_wins(const OwnerKey &key, const Vec3<double> &pos, double score,
                      const OwnerRay &previous)
{
    if(!previous.valid || score > previous.score) {return true;}
    if(score < previous.score) {return false;}
    return std::tie(key.identity.id, key.identity.child, key.identity.generation,
                    pos[0], pos[1], pos[2], key.rank, key.index)
         < std::tie(previous.key.identity.id, previous.key.identity.child, previous.key.identity.generation,
                    previous.pos[0], previous.pos[1], previous.pos[2], previous.key.rank, previous.key.index);
}

static void merge_reply(OwnerReply &target, const OwnerReply &incoming)
{
    target.suppress |= incoming.suppress;
    for(int d = 0; d < 2; d++) {
        auto &best = target.rays[d];
        const auto &next = incoming.rays[d];
        if(next.valid && ray_wins(next.key, next.pos, next.score, best)) {best = next;}
    }
}
static bool resolve_neighbors(const OwnerQuery &query, const std::vector<int> &candidates,
                              const DriftKickTableView &tables, OwnerReply &result)
{
    result = {};
    particle_data drifted_particle;
    gas_cell_data drifted_cell;
    auto eos = eos_tables_view();
#if defined(EOS_TILLOTSON) || defined(EOS_ANEOS)
    eos.limits_host = eos.limits_device = nullptr;
#endif
    for(int j : candidates) {
        if(!cr_shock_gas_state(P[j], CellP[j])) {continue;}
        if((query.seed.rank == ThisTask && query.seed.index == j) ||
           (query.frontier.rank == ThisTask && query.frontier.index == j)) {continue;}
#ifdef HYDRO_MULTIFLUID
        if(!same_lagrangian_fluid_id(query.fluid, P[j].FluidType)) {continue;}
#endif
        const auto clock = P[j].Ti_current;
        if(clock < 0 || clock > All.Ti_Current) {return false;}
        const particle_data *particle = &P[j];
        const gas_cell_data *cell = &CellP[j];
        if(clock < All.Ti_Current) {
            /* Private staging follows the same one-interval drift as the owner.
             * This does not alter solved gradients or any live hydro slots. */
            drifted_particle = *particle;
            drifted_cell = *cell;
            drift_particle_impl(0, All.Ti_Current, &drifted_particle, &drifted_cell, &tables, &eos);
            if(gizmo_controlled_stop_local_reason()) {return false;}
            particle = &drifted_particle;
            cell = &drifted_cell;
        }
        if(!cr_shock_gas_state(*particle, *cell)) {continue;}
        const Vec3<double> position = particle->Pos;
        if(!std::isfinite(position[0]) || !std::isfinite(position[1]) || !std::isfinite(position[2])) {
            return false;
        }
        Vec3<double> offset = position - query.pos;
        nearest_xyz(offset);
        const double r2 = offset.norm_sq();
        if(!(r2 > 0.)) {continue;}
        const double normal_displacement = dot(offset, query.normal);
        const double r = sqrt(r2);
        const auto candidate = classify_cell(*particle, *cell);
        const bool aligned = candidate.valid && dot(candidate.normal, query.normal) >= cone_cos;
        const auto identity = owner_identity(j);
        if(query.request == 0) {
            const double h = DMAX(query.h, particle->KernelRadius);
            if(aligned && (candidate.compression > query.compression ||
               (candidate.compression == query.compression && identity.order() < query.seed.identity.order())) &&
               r2 < h*h && fabs(normal_displacement) >= cone_cos*r) {
                result.suppress = true;
            }
        }
        if(r2 >= query.h*query.h || (candidate.valid && !aligned)) {continue;}
        for(int d = 0; d < 2; d++) {
            if(query.request && query.request != d+1) {continue;}
            const double score = (d == 0 ? 1 : -1) * normal_displacement/r;
            auto &best = result.rays[d];
            const OwnerKey key{identity, ThisTask, j};
            if(!(score > cone_cos) || !ray_wins(key, position, score, best)) {continue;}
            best = {};
            best.key = key;
            best.pos = position;
            best.h = particle->KernelRadius;
            best.score = score;
            best.candidate = candidate.valid;
            best.valid = true;
            if(!best.candidate) {
                auto &state = best.endpoint;
                state.pos = best.pos;
                state.velocity = cell->VelPred;
                state.pressure = cell->Pressure;
                state.density = cell->Density;
#ifdef COOLING
                state.thermal_energy = cell->InternalEnergyPred;
#endif
                state.gas_gamma = cell->gamma_eos_value();
                state.cr_gamma = 4./3.;
                state.p_cr = cr_pressure_and_gamma(*particle, *cell, &state.cr_gamma);
                state.p_wave = scattering_wave_pressure(*cell);
                state.sound = cell->effective_soundspeed();
#ifdef MAGNETIC
                state.bfield = cell->Bfield();
#endif
                state.valid = true;
            }
        }
    }
    return true;
}

static int shock_max_all(int local)
{
    if(NTask <= 1) {return local;}
    int result = 0;
    MPI_Allreduce(&local, &result, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    return result;
}

static bool shock_route_exchange(const std::vector<std::vector<OwnerQuery>> &outgoing,
                                 std::vector<OwnerReply> &resolved,
                                 const ModeBTopleafMap *topology,
                                 const DriftKickTableView &tables, size_t max_env)
{
    if(NTask <= 1) {return true;}
    BoundedPeerExchangeCore transport;
    std::vector<int> counts, peers;
    std::vector<const void *> sends, reply_sends;
    std::vector<void *> receives, reply_receives;
    std::vector<std::vector<OwnerReply>> replies;
    int local_error = transport.reserve(NTask);
    try {
        counts.resize(NTask);
        peers.reserve(NTask);
        sends.resize(NTask);
        reply_sends.resize(NTask);
        receives.resize(NTask);
        reply_receives.resize(NTask);
        replies.resize(NTask);
        for(int rank = 0; rank < NTask; rank++) {
            counts[rank] = (int)outgoing[rank].size();
            sends[rank] = outgoing[rank].data();
            replies[rank].resize(counts[rank]);
            reply_receives[rank] = replies[rank].data();
        }
    } catch(const std::bad_alloc &) {local_error = 1;}
    if(shock_max_all(local_error)) {return false;}
    transport.exchange_counts(counts.data());
    size_t total_received = 0;
    int largest_peer = 0;
    for(int rank = 0; rank < NTask; rank++) {
        total_received += transport.recv_counts[rank];
        largest_peer = std::max(largest_peer, transport.recv_counts[rank]);
    }
    /* Pack small peers together while retaining capacity for one wide row. */
    const int batch_size = std::max(largest_peer, (int)std::min(total_received, max_env));
    std::vector<OwnerQuery> incoming;
    std::vector<OwnerReply> output;
    try {
        incoming.resize(batch_size);
        output.resize(batch_size);
    } catch(const std::bad_alloc &) {local_error = 1;}
    if(shock_max_all(local_error)) {return false;}
    transport.post_reply_recvs(reply_receives.data(), sizeof(OwnerReply));
    transport.post_query_sends(sends.data(), sizeof(OwnerQuery));
    const size_t payload_budget = (size_t)batch_size * (sizeof(OwnerQuery) + sizeof(OwnerReply));
    while(transport.select_group(payload_budget, sizeof(OwnerQuery), sizeof(OwnerReply), peers)) {
        int next = 0;
        for(size_t k = 0; k < peers.size(); k++) {
            receives[k] = incoming.data() + next;
            reply_sends[k] = output.data() + next;
            next += transport.recv_counts[peers[k]];
        }
        transport.receive_group(peers, receives.data(), sizeof(OwnerQuery));
        const bool skip_group = local_error || gizmo_controlled_stop_local_reason();
        int group_error = 0;
#ifdef _OPENMP
#pragma omp parallel if(gizmo_host_threads_take(HOST_THREAD_NEIGHBOUR_WORK, next)) reduction(|:group_error)
#endif
        {
            std::vector<int> local_candidates;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
            for(int k = 0; k < next; k++) {
                output[k] = {};
                if(skip_group || gizmo_controlled_stop_local_reason()) {group_error = 1; continue;}
                const auto &row = incoming[k];
                if(row.count <= 0 || row.count > NODELISTLENGTH) {group_error = 1; continue;}
                bool valid_row = true;
                for(int j = 0; j < row.count; j++) {
                    const int leaf = topology->topleaf_of(row.nodes[j], All.TreeNodeIndexBase);
                    if(leaf < 0 || leaf >= NTopleaves || DomainTask[leaf] != ThisTask) {valid_row = false;}
                }
                if(!valid_row) {group_error = 1; continue;}
                try {
                    local_candidates.clear();
                    mode_b_walk_from_start_nodes(row.pos.data_ptr(), row.h, GHOST_TYPE_0,
                        row.request == 0 ? MODE_B_SEARCH_SYMMETRIC : MODE_B_SEARCH_ONEWAY,
                        MODE_B_RADIUS_DEFAULT, row.nodes, row.count, local_candidates);
                    if(!resolve_neighbors(row, local_candidates, tables, output[k])) {
                        output[k] = {};
                        group_error = 1;
                    }
                } catch(const std::bad_alloc &) {group_error = 1;}
            }
        }
        local_error |= group_error;
        int ticket = transport.send_group_replies(peers, reply_sends.data(), sizeof(OwnerReply));
        transport.wait_group_replies(ticket);
    }
    transport.finish(sizeof(OwnerReply));
    if(shock_max_all(local_error || gizmo_controlled_stop_local_reason())) {return false;}
    for(int p = 0; p < NTask; p++) {
        for(int pos = 0; pos < counts[p]; pos++) {
            merge_reply(resolved[outgoing[p][pos].slot], replies[p][pos]);
        }
    }
    return true;
}

static bool shock_route_batch(const std::vector<OwnerQuery> &queries,
                              std::vector<OwnerReply> &resolved,
                              const ModeBTopleafMap *topology,
                              const DriftKickTableView &tables)
{
    /* Cap total exported envelopes in each local bunch. A row is tried before
     * advancing the cursor, so splitting never silently omits an owner. */
    const size_t record_bytes = sizeof(OwnerQuery) + sizeof(OwnerReply);
    const size_t max_env = std::max(size_t(1), std::min(comm_chunk_bytes(), (size_t)INT_MAX) / record_bytes);
    size_t cursor = 0;
    while(shock_max_all(cursor < queries.size())) {
        std::vector<std::vector<OwnerQuery>> outgoing;
        int local_error = 0;
        try {
            outgoing.resize(NTask);
            ModeBExportSink sink;
            sink.ensure_size(NTask);
            std::vector<int> candidates;
            size_t size = 0;
            for(; cursor < queries.size(); cursor++) {
                if(gizmo_controlled_stop_local_reason()) {local_error = 1; break;}
                auto row = queries[cursor];
                row.slot = (int)cursor;
                candidates.clear();
                int mode = row.request == 0 ? MODE_B_SEARCH_SYMMETRIC : MODE_B_SEARCH_ONEWAY;
                sink.clear_all();
                if(NTask > 1) {
                    mode_b_walk_and_export(row.pos.data_ptr(), row.h, GHOST_TYPE_0, mode,
                        MODE_B_RADIUS_DEFAULT, &candidates, *topology, sink);
                } else {
                    mode_b_local_neighbor_walk(row.pos.data_ptr(), row.h, GHOST_TYPE_0, mode,
                                               MODE_B_RADIUS_DEFAULT, candidates);
                }
                size_t extra = 0;
                for(int peer : sink.touched_peers) {
                    extra += (sink.nodes_per_peer[peer].size() + NODELISTLENGTH - 1) / NODELISTLENGTH;
                }
                /* Keep one wide row intact, as in the ordinary neighbor runner. */
                if(extra > (size_t)INT_MAX / record_bytes) {local_error = 1; break;}
                if(size && size + extra > max_env) {break;}
                if(!resolve_neighbors(row, candidates, tables, resolved[cursor])) {local_error = 1; break;}
                for(int peer : sink.touched_peers) {
                    const auto &nodes = sink.nodes_per_peer[peer];
                    for(size_t start = 0; start < nodes.size(); start += NODELISTLENGTH) {
                        row.count = (int)std::min(nodes.size() - start, (size_t) NODELISTLENGTH);
                        for(int j = 0; j < row.count; j++) {row.nodes[j] = nodes[start + j];}
                        std::fill(row.nodes + row.count, row.nodes + NODELISTLENGTH, -1);
                        outgoing[peer].push_back(row);
                    }
                }
                size += extra;
                if(size >= max_env) {++cursor; break;}
            }
        } catch(const std::bad_alloc &) {local_error = 1;}
        if(shock_max_all(local_error || gizmo_controlled_stop_local_reason())) {return false;}
        int local_remote = 0;
        for(const auto &peer : outgoing) {if(!peer.empty()) {local_remote = 1; break;}}
        if(shock_max_all(local_remote) && !shock_route_exchange(outgoing, resolved, topology, tables, max_env)) {return false;}
    }
    return true;
}

struct ShockPublication {
    int index;
    double mach = 0., energy = 0., speed = 0.;
    integertime expiry = 0;
};

static void shock_evaluate_crossing(int i, const Vec3<double> &normal, const ShockEndpoint &upstream,
                                    const ShockEndpoint &downstream, ShockPublication &publication)
{
    if(!upstream.valid || !downstream.valid) {return;}
    const double p1 = upstream.pressure, p2 = downstream.pressure;
    const double rho1 = upstream.density * All.cf_a3inv;
    const double rho2 = downstream.density * All.cf_a3inv;
    if(!(p1 > 0.) || !(p2/p1 >= jump_min) || !(rho1 > 0.) || !(rho2/rho1 >= jump_min)) {return;}

    const auto &x1 = upstream.pos;
    const auto &x2 = downstream.pos;
    Vec3<double> dv = downstream.velocity - upstream.velocity;
    NGB_SHEARBOX_BOUNDARY_VELCORR_(x1, x2, dv, -1);
    dv *= 1. / All.cf_atime;
    if(All.ComovingIntegrationOn) {
        Vec3<double> dx = x2 - x1;
        nearest_xyz(dx);
        dv += dx * (All.cf_atime * All.cf_hubble_a);
    }
    if(!(dot(dv, normal) > 0.)) {return;}

    const double gamma_cr = upstream.cr_gamma;
    const double pcr1 = upstream.p_cr;
    const double pwave1 = upstream.p_wave;
    const double gamma_gas = upstream.gas_gamma;
    /* CellP.Pressure is the total gas+CR pressure.  Equation (8) weights
     * the distinct components; do not add non-thermal pressure to p1 a
     * second time. Scattering-wave packets use gamma=3/2 in the EOS. */
    const double pgas1 = DMAX(p1-pcr1-pwave1, 0.);
    const double gamma_eff = (gamma_gas*pgas1 + gamma_cr*pcr1 + 1.5*pwave1) / p1;
    const double compression = rho2/rho1;
    const double mach2 = (p2/p1 - 1.) * compression / (gamma_eff * (compression-1.));
    if(!(mach2 >= shock_mach_min*shock_mach_min) || !std::isfinite(mach2)) {return;}
#ifdef CR_SHOCK_IDEAL_THERMAL_GAS
    const double pgas2 = p2 - downstream.p_cr - downstream.p_wave;
#ifndef COOLING
    if(!(pgas1 > 0.) || !(pgas2 > 0.)) {return;}
    const double entropy_jump = log(pgas2 / pgas1) - gamma_gas * log(compression);
    if(!(entropy_jump >= 0.003) || !std::isfinite(entropy_jump)) {return;}
#else
    // A nearly reversible thermal jump cannot fund acceleration.
    if(pgas1 > 0. && pgas2 > 0. && downstream.thermal_energy > upstream.thermal_energy &&
       fabs(log(pgas2 / pgas1) - gamma_gas * log(compression)) < 0.003) {return;}
#endif
#endif
    publication.mach = sqrt(mach2);
    const auto &crossing = CellP[i].CRShock;
    if(!cr_shock_thermal_donor(P[i], CellP[i]) || All.Ti_Current < crossing.expiry ||
       All.Ti_Current < crossing.accepted_expiry || All.Ti_Current >= TIMEBASE ||
       P[i].integertime_step() <= 0) {return;}
    const double shock_speed = sqrt(mach2) * upstream.sound;
    if(!(shock_speed > 0.) || !std::isfinite(shock_speed)) {return;}
#ifdef COOLING
    // A cool downstream state can be physical, but its jump must agree with
    // the velocity jump implied by mass and momentum conservation.
    if(downstream.thermal_energy <= upstream.thermal_energy) {
        const double reconstructed_jump = shock_speed * (1. - 1. / compression);
        if(!(dot(dv, normal) <= 4. * reconstructed_jump)) {return;}
    }
#endif

    const double volume = P[i].Mass / (CellP[i].Density * All.cf_a3inv);
    if(!(volume > 0.)) {return;}
    double obliquity = 1.;
#ifdef MAGNETIC
    const Vec3<double> b1 = upstream.bfield;
    const double b2 = b1.norm_sq();
    if(b2 > 0.) {
        const double cos_theta = fabs(dot(b1, normal)) / sqrt(b2);
        const double theta_bn = acos(DMIN(cos_theta, 1.));
        /* Quasi-parallel proton-injection fit of Pais et al. (2018,
         * arXiv:1805.00128), their Eq. 2.  Boess et al. record theta_Bn
         * but do not publish the efficiency fit used in their runs. */
        obliquity = 0.5 * (tanh((M_PI/4. - theta_bn) / (M_PI/18.)) + 1.);
    }
#endif
#if NUMDIMS == 1
    const double area = 1.;
#elif NUMDIMS == 2
    const double area = sqrt(volume);
#else
    const double area = pow(volume, 2./3.);
#endif
    /* Kinetic flux loss through the reconstructed shock surface (Boess et al., Eq. 9). */
    const double dissipated = 0.5 * rho1 * shock_speed*shock_speed*shock_speed
                            * (1. - 1./(compression*compression)) * area;
    double injection_power = cr_efficiency * obliquity * dissipated;
#if defined(CR_SHOCK_IDEAL_THERMAL_GAS) && !defined(COOLING)
    const double downstream_u = (pgas2 / downstream.density) / (gamma_gas - 1.);
    const double irreversible_heat = downstream_u * (-expm1(-entropy_jump));
    injection_power = DMIN(injection_power, rho1 * shock_speed * area * irreversible_heat);
#endif
    if(!(injection_power > 0.) || !std::isfinite(injection_power)) {return;}

    /* A primary may remain a candidate on several consecutive active
     * steps. Do not inject it again until one reconstructed shock-crossing
     * time has elapsed. */
    const double dt_unit = unit_integertime_in_physical(i, P);
    const double crossing_time = P[i].KernelRadius * All.cf_atime / shock_speed;
    const double event_energy = injection_power * crossing_time;
    if(!(dt_unit > 0.) || !std::isfinite(dt_unit) || !(event_energy > 0.) || !std::isfinite(event_energy)) {return;}
    const integertime ticks_left = TIMEBASE - All.Ti_Current;
    const double ticks = ceil(crossing_time / dt_unit);
    const integertime crossing_ticks = ticks < (double)ticks_left ? (integertime)DMAX(1., ticks) : ticks_left;
    publication.energy = event_energy;
    publication.speed = shock_speed;
    publication.expiry = All.Ti_Current + crossing_ticks;
}

struct PendingShock {
    OwnerQuery seed;
    OwnerRay ray[2];
};

static bool shock_resolve_window(std::vector<PendingShock> &primaries, const DriftKickTableView &tables,
                                 const ModeBTopleafMap *topology, double reach)
{
    bool valid = true;
    for(int depth = 0; depth < max_walk_steps; depth++) {
        std::vector<OwnerQuery> batch;
        std::vector<std::pair<int,int>> destinations;
        std::vector<OwnerReply> replies;
        try {
            for(size_t k = 0; k < primaries.size(); k++) {
                auto &primary = primaries[k];
                if(depth == 0) {
                    batch.push_back(primary.seed);
                    destinations.emplace_back(k, -1);
                    continue;
                }
                if(!primary.ray[0].valid || !primary.ray[1].valid) {continue;}
                bool passes = true;
                for(int d = 0; d < 2; d++) {
                    auto &current = primary.ray[d];
                    if(!current.candidate) {continue;}
                    auto displacement = current.pos - primary.seed.pos;
                    nearest_xyz(displacement);
                    const double margin = reach * primary.seed.h - current.h;
                    if(!(margin >= 0.) || !(displacement.norm_sq() <= margin * margin)) {
                        current.valid = false;
                        passes = false;
                    }
                }
                if(!passes) {continue;}
                for(int d = 0; d < 2; d++) {
                    const auto &current = primary.ray[d];
                    if(!current.candidate) {continue;}
                    auto request = primary.seed;
                    request.request = d+1;
                    request.pos = current.pos;
                    request.h = current.h;
                    request.frontier = current.key;
                    batch.push_back(request);
                    destinations.emplace_back(k, d);
                }
            }
            replies.resize(batch.size());
        } catch(const std::bad_alloc &) {valid = false;}
        if(shock_max_all(!valid || gizmo_controlled_stop_local_reason())) {valid = false; break;}
        if(!shock_max_all(!batch.empty())) {break;}
        if(!shock_route_batch(batch, replies, topology, tables)) {valid = false; break;}
        for(size_t k = 0; k < replies.size(); k++) {
            auto &primary = primaries[destinations[k].first];
            int direction = destinations[k].second;
            const auto &answer = replies[k];
            if(direction < 0) {
                if(!answer.suppress) {
                    primary.ray[0] = answer.rays[0];
                    primary.ray[1] = answer.rays[1];
                }
            } else {
                primary.ray[direction] = answer.rays[direction];
            }
        }
    }

    return valid;
}

} /* namespace */

void cr_shock_surface_reconstruction(void)
{
    if(!gizmo_sym_any_active_global) {return;}
    if(shock_max_all(gizmo_controlled_stop_local_reason() != 0)) {return;}
    const auto tables = drift_kick_table_view_host();
    const int n_active = gizmo_sym_num_active;
    const int *active = gizmo_sym_active_indices;
    const double reach = DMAX(6., gizmo_ghost_safety_factor());

    /* Work through all depths for a bounded window before starting another.
     * Only compact final updates survive a window, and all writes are deferred
     * until every rank has resolved all windows successfully. */
    constexpr size_t max_window = 4096;
    constexpr size_t bytes_per_seed = sizeof(PendingShock) + 2 *
        (sizeof(OwnerQuery) + sizeof(std::pair<int, int>) + sizeof(OwnerReply));
    const size_t window_limit = std::max(size_t(1), std::min(max_window, comm_chunk_bytes() / bytes_per_seed));
    std::vector<int> prefiltered_rows;
    const bool use_prefilter = (n_active >= 1024 &&
        cr_shock_prefilter_candidates_gpu(active, n_active, 0.99 * shock_compression_min, prefiltered_rows) != 0);
    const int scan_len = use_prefilter ? (int) prefiltered_rows.size() : n_active;
    std::vector<PendingShock> primaries;
    std::vector<ShockPublication> publications;
    const ModeBTopleafMap *topology = nullptr;
    bool tree_ready = false;
    bool valid = true;
    int cursor = 0;
    while(shock_max_all(cursor < scan_len)) {
        primaries.clear();
        try {
            for(; cursor < scan_len && primaries.size() < window_limit; cursor++) {
                const int row = use_prefilter ? prefiltered_rows[(size_t) cursor] : cursor;
                const int i = active[row];
                const auto candidate = classify_cell(P[i], CellP[i]);
                if(!candidate.valid) {continue;}
                OwnerQuery query{};
                query.seed = {owner_identity(i), ThisTask, i};
                query.frontier = query.seed;
                query.normal = candidate.normal;
                query.compression = candidate.compression;
                query.h = P[i].KernelRadius;
#ifdef HYDRO_MULTIFLUID
                query.fluid = P[i].FluidType;
#endif
                const auto status = shock_position(i, tables, query.pos);
                if(status == ShockPositionStatus::Invalid) {valid = false; break;}
                if(status == ShockPositionStatus::Removed) {continue;}
                if(primaries.capacity() == 0) {primaries.reserve(window_limit);}
                primaries.push_back({query, {}});
            }
        } catch(const std::bad_alloc &) {valid = false;}
        if(shock_max_all(!valid || gizmo_controlled_stop_local_reason())) {valid = false; break;}
        if(!shock_max_all(!primaries.empty())) {break;}
        if(!tree_ready) {
            valid = Nodes && Nextnode && All.TreeNodeIndexBase > 0;
            if(valid && NTask > 1) {
                try {
                    /* Reuse a current source-reach map when available. Without
                     * one the walker uses its conservative tree-node bounds. */
                    topology = &mode_b_topleaf_map_current();
                } catch(const std::bad_alloc &) {valid = false;}
            }
            if(shock_max_all(!valid)) {valid = false; break;}
            tree_ready = true;
        }
        if(!shock_resolve_window(primaries, tables, topology, reach)) {valid = false; break;}
        try {
            for(const auto &primary : primaries) {
                const auto &upstream = primary.ray[0];
                const auto &downstream = primary.ray[1];
                if(!upstream.valid || !downstream.valid || upstream.candidate || downstream.candidate) {continue;}
                if(upstream.key.rank == downstream.key.rank && upstream.key.index == downstream.key.index) {continue;}
                ShockPublication publication{primary.seed.seed.index};
                shock_evaluate_crossing(publication.index, primary.seed.normal, upstream.endpoint,
                                        downstream.endpoint, publication);
                if(publication.expiry > 0
#ifdef OUTPUT_SHOCK_MACH_NUMBER
                   || publication.mach > 0.
#endif
                ) {
                    publications.push_back(publication);
                }
            }
        } catch(const std::bad_alloc &) {valid = false;}
        if(shock_max_all(!valid || gizmo_controlled_stop_local_reason())) {valid = false; break;}
    }

    if(!valid) {
        gizmo_request_controlled_stop(7711, "owner shock exchange failed before publications", __FILE__, __LINE__, __func__);
        return;
    }
    if(n_active < 1024 || cr_shock_clear_expired_gpu(active, n_active) == 0) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_NEIGHBOUR_WORK, n_active))
#endif
        for(int row = 0; row < n_active; ++row) {
            auto &crossing = CellP[active[row]].CRShock;
            if(crossing.expiry > 0 && All.Ti_Current >= crossing.expiry) {crossing.clear_balance();}
        }
    }
    const size_t n_publications = publications.size();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if(gizmo_host_threads_take(HOST_THREAD_NEIGHBOUR_WORK, n_publications))
#endif
    for(size_t row = 0; row < n_publications; row++) {
        const auto &publication = publications[row];
        auto &cell = CellP[publication.index];
#ifdef OUTPUT_SHOCK_MACH_NUMBER
        cell.ShockMachNumber = DMAX(cell.ShockMachNumber, publication.mach);
#endif
        if(publication.expiry > 0) {
            cell.CRShock.remaining = publication.energy;
            cell.CRShock.speed = publication.speed;
            cell.CRShock.expiry = publication.expiry;
        }
    }
}

#else

void cr_shock_surface_reconstruction(void) {}

#endif
