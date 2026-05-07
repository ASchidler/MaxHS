/***********[maxsolver.cc]
Copyright (c) 2012-2013 Jessica Davies, Fahiem Bacchus

Permission is hereby granted, free of charge, to any person obtaining a
copy of this software and associated documentation files (the
"Software"), to deal in the Software without restriction, including
without limitation the rights to use, copy, modify, merge, publish,
distribute, sublicense, and/or sell copies of the Software, and to
permit persons to whom the Software is furnished to do so, subject to
the following conditions:

The above copyright notice and this permission notice shall be included
in all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE
LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION
OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION
WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

***********/

#include <zlib.h>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <unordered_set>
#include <utility>

#include "../core/assumptions.h"
#include "../core/maxsolver.h"
#include "../core/sortnet.h"
#include "../core/summanager.h"
#include "../core/wcnf.h"
#include "../ifaces/cadicalsatsolver.h"
#include "../ifaces/optimizer.h"
#include "../ifaces/greedysolver.h"
#include "../ifaces/muser.h"
#include "../ifaces/satsolver.h"
#include "../utils/io.h"
#include "../utils/params.h"

#ifdef GLUCOSE
#include "../glucose/utils/System.h"
#else
#include "../minisat/utils/System.h"
#endif

using namespace MaxHS;
using namespace MaxHS_Iface;

using std::cout;
using std::pair;

MaxSolver::MaxSolver(Wcnf* f)
    :  // many of are already default initialized...but for clarity
      theWcnf{f},
      bvars{f},
      satsolver{new MaxHS_Iface::cadicalSolver()},
      muser{new MaxHS_Iface::Muser{satsolver, bvars}},
      //  greedySatSolver {nullptr},
      absGap{params.tolerance},
      UBmodel(bvars.n_vars(), l_Undef),
      UBmodelSofts(theWcnf->nSofts(), l_False),
      tmpModelSofts(theWcnf->nSofts(), l_False),
      bLitOccur(bvars.n_blits(), 0),
      blit_lt{&bLitOccur, bvars, false},
      blit_gt{&bLitOccur, bvars, true} {
  params.instance_file_name = theWcnf->fileName();
  if (theWcnf->integerWts()) {
    wt_fmt.precision(0);
    absGap = 0.75;
  } else
    wt_fmt.precision(6);

  summations = new SumManager(bvars, this, muser, satsolver);
  greedysolver = new MaxHS_Iface::GreedySolver{bvars, summations};
  satsolver->set_option("phase", false);
  if (params.sverbosity) {
    satsolver->set_option("verbose", params.sverbosity);
    satsolver->set_option("report", 1);
    satsolver->set_option("quiet", 0);
    if (params.sverbosity > 2) { satsolver->set_option("log", 1); }
  } else {
    satsolver->set_option("report", 0);
    satsolver->set_option("quiet", 1);
  }
}

MaxSolver::~MaxSolver() {
  delete satsolver;
  delete greedysolver;
  // if (greedySatSolver)
  //  delete greedySatSolver;
  delete summations;
  delete optimizer;
}

uint64_t MaxSolver::UB() const {
  assert(theWcnf->totalClsWt() >= sat_wt);
  return theWcnf->totalClsWt() - sat_wt;
}

bool MaxSolver::check_termination() const {
  if (params.optimizer == "scip_exact") {
    if (LB().abs_diff(UB()).as_double() <= absGap)
      return true;
    if (LB() > WeightEstimate(UB()) + absGap)
      return true;
  } else {
    if (fabs(LB().as_double() - static_cast<long double>(UB())) <= absGap) return true;
    if (LB().as_double() > static_cast<long double>(UB()) + absGap) return true;
  }
  return false;
}

bool MaxSolver::check_termination(const std::string& location) {
  if ((params.optimizer == "scip_exact" && LB().abs_diff(UB()).as_double() <= absGap) ||
    (params.optimizer != "scip_exact" && fabs(LB().as_double() - static_cast<long double>(UB())) <= absGap)) {
    optFound("c Solved by " + location + ".");
    // cout << "theWcnf->totalClsWt(): " << theWcnf->totalClsWt() << "\n";
    // cout << "sat_wt: " << sat_wt << "\n";
    // cout << "theWcnf->totalWt(): " << theWcnf->totalWt() << "\n";
    // cout << "theWcnf->nSofts(): " << theWcnf->nSofts() << "\n";
    // cout << "baseCost(): " << theWcnf->baseCost() << "\n";
    // cout << "theWcnf->n_non_unit_softs(): " << theWcnf->n_non_unit_softs() << "\n";
    // cout << "theWcnf->totalClsWt(): " << theWcnf->totalClsWt() << "\n";
    // theWcnf->printDimacs();
    return true;
  }

  if ((params.optimizer == "scip_exact" && LB() > WeightEstimate(UB()) + absGap) ||
    (params.optimizer != "scip_exact" && LB().as_double() > static_cast<long double>(UB()) + absGap)) {
    if (LB().as_double() / static_cast<long double>(UB()) <= 1e-2) {
      optFound("c Solved to within Optimizer tolerance by " + location + ".");
      return true;
    }
    cout << "c ERROR after " << location << ". Lower bound " << LB()
         << " exceeding upper bound " << UB() << std::endl;
        optFound("c Solved by " + location + ".");
    return true;
  }
  return false;
}

void MaxSolver::solve() {
  globalStartTime = cpuTime();
  if (theWcnf->isUnsat()) {
    cout << "c Unsat Found by theWcnf" << std::endl;
    unsatFound();
    return;
  }
  //*******************************************************************
  //  Set up sat solver                                               *
  //*******************************************************************
  addHards(satsolver);
  addSofts(satsolver);
  // Non-unit softs sc contain b-variables b. -sc --> b. But sc does
  // not imply -b. We can periodically test if the soft is satisfied
  // and force -b by first setting up the appropriate data structures.
  if (!params.fbeq)
    initSftSatisfied();
  else
    addSoftEqs(satsolver, false);
  if (params.verbosity > 0) printNclausesInSatSolver("Before solving");

  //*******************************************************************
  // Check if hards are satisfiable and if (simplified) instance has  *
  // zero optimal. Update upper and lower bounds                      *
  //*******************************************************************
  auto hards_are_sat = satsolver->solve();
  if (hards_are_sat == l_False) {
    unsatFound();
    return;
  }
  updateUB();
  // double isolve_time = cpuTime() - globalStartTime;
  log(1, "c Hards are SAT (feasible solutions exist)\n");
  log(1, "c Initial SAT solve took ", time_fmt(cpuTime() - globalStartTime),
      "\n");
  log(1, "c UB from initial solve = ", UB(), "\n");
  // find disjoint conflicts (allows checking if optimal is zero)
  auto start_time_disjn = cpuTime();
  if (params.dsjnt_phase) {
    if (theWcnf->is_hitting_set_problem())
      disjointPhase(params.dsjnt_cpu_for_hs);
    else
      disjointPhase();
  }
  log(1, "c Disjoint Phase took ", time_fmt(cpuTime() - start_time_disjn),
      "\n");
  if (check_termination("disjoint phase")) return;

  updateLB(WeightEstimate(getForcedWt()));  // get forced weight.
  updateUB();
  if (check_termination("Init Bounds")) return;
  // add forced negated b-vars to sat solver

  if (!params.fbeq) satSolverAddBvarsFromSofts();
  satsolver->updateFixed();  // retrieve fixed values from sat solver
  if (params.verbosity > 0) {
    cout << "c Init Bnds: SAT Time " << time_fmt(satsolver->solveTime())
        << std::endl;
    cout << "c Init Bnds: LB =" << LB() << " UB = " << UB()
        << std::endl;
    cout << "c Init Bnds: Forced " << satsolver->getNFixed() << " literals." << std::endl;
  }

  //*******************************************************************
  // Now solve dependent on instance properties                       *
  //*******************************************************************
  if (params.use_lsu_slv &&
      theWcnf->nSofts() <= static_cast<size_t>(params.lsu_max_vars)) {
    log(1, "c Instance has a small number of softs. Trying LSU\n");
    if (solve_lsu()) return;
  }
  if (params.use_hs_slv && theWcnf->is_hitting_set_problem()) {
    log(1, "c Instance is hitting set problem\n");
    if (solve_hitting_set()) return;
  }
  // Other problems
  // find seedable clauses for Optimizer and greedy solver and summation clustering
  Seed_type seed_type;
  if (static_cast<size_t>(params.seed_all_limit) >= theWcnf->nVars() ||
      theWcnf->orig_all_lits_are_softs())
    seed_type = Seed_type::all;
  else if (params.seed_type == 3)
    seed_type = Seed_type::mixed;
  else if (params.seed_type == 2)
    seed_type = Seed_type::non_cores;
  else if (params.seed_type == 1)
    seed_type = Seed_type::cores;
  else
    seed_type = Seed_type::none;
  log(1, "c Seeding type = ", static_cast<int>(seed_type), '\n');

  for (auto& cls : find_seeding_clauses(seed_type)) {
    store_optimizer_greedy_cls(cls);
  }
  log(1, "c Seeding clauses found = ", optimizerClauses.size(), '\n');

  for (const auto& cls : dsjnt_cores) store_optimizer_greedy_cls(cls);

  optimizer = optimizer_create(bvars, summations, UBmodelSofts, UBmodel,
                    theWcnf->integerWts());
  if (!optimizer) {
    cout << "c ERROR. Problem initializing Optimizer\n";
    return;
  }
  if (!optimizer->is_valid())
    cout << "c ERROR. Problem initializing Optimizer\n";

  if (allClausesSeeded) {
    // when all clauses feed to optimizer we will do a special greedy phase to
    // get a better upper bound model then start up optimizer. We do
    // we want the greedy phase to start with only the disjoint cores.
    // and we do not want the found greedy cores to be given to optimizer.
    greedyClauses.clear();
    if (params.verbosity > 0) cout << "c All clauses seeded into Optimizer\n";
  }
  // mutexes processing.
  processMutexes();

  // Solve.
  if (allClausesSeeded && allClausesSeeded_maxsat())
    return;
  seqOfSAT_maxsat();
}

bool MaxSolver::solve_hitting_set() {
  // use the IP solver for hitting set problems
  optimizer = optimizer_create(bvars,
                    summations,
                    UBmodelSofts,
                    UBmodel,
                    theWcnf->integerWts(),
                    Optimizer_solver_type::no_lp);

  if (!optimizer) {
    cout << "c ERROR. Problem initializing Optimizer\n";
    exit(0);
  }

  auto n_optimizer_cls = optimizerAddNewForcedBvars();
  size_t n_optimizer_lits = n_optimizer_cls;

  for (auto& cls : find_seeding_clauses(Seed_type::all_no_limit)) {
    ++n_optimizer_cls;
    n_optimizer_lits += cls.size();
    optimizerAddCls(vector<Lit>(cls));
  }
  float ave_cls_size = n_optimizer_cls ? static_cast<float>(n_optimizer_lits) / static_cast<float>(n_optimizer_cls) : 0;

  int n_dsjnt_cores{};
  for (auto& cls : dsjnt_cores)
    if (static_cast<float>(cls.size()) <= ave_cls_size) {
      ++n_optimizer_cls;
      ++n_dsjnt_cores;
      n_optimizer_lits += cls.size();
      optimizerAddCls(vector<Lit>(cls));
    }
  ave_cls_size = n_optimizer_cls ? static_cast<float>(n_optimizer_lits) / static_cast<float>(n_optimizer_cls) : 0;

  log(1, "c Optimizer: += ", n_optimizer_cls,
      " Average size = ", fix4_fmt(ave_cls_size), '\n');
  log(1, "c Optimizer added ", n_dsjnt_cores, " cores from disjoint phase\n");

  vector<Lit> optimizerSoln;

  std::pair<WeightEstimate, Optimizer_soln_status> optimizer_ret =
      optimizer->solveBudget(optimizerSoln, 0, params.hs_cpu, Optimizer_callback_type::stop_less_than_ub);
  // std::pair<Weight, Optimizer_soln_status> optimizer_ret = optimizer->solve(
  //     optimizerSoln, 0, optimizer_callback_type::no_callback);
  WeightEstimate optimizerLB = optimizer_ret.first;
  Optimizer_soln_status optimizerStatus = optimizer_ret.second;

  if (optimizerStatus == Optimizer_soln_status::error) {
    printErrorAndExit("c ERROR: Optimizer::solve() in solve_hitting_set failed");
    return false;
  } else if (optimizerStatus == Optimizer_soln_status::no_solution) {
    log(1, "c Optimizer could not find a solution for hitting set problem\n");
    return false;
  } else if (optimizerStatus == Optimizer_soln_status::feasible ||
             optimizerStatus == Optimizer_soln_status::optimal) {
    updateLB(optimizerLB);
    auto optimizerSolnWt = getWtOfBvars(optimizerSoln);  // solution cost is UB
    reportOptimizer(optimizerLB, optimizerSolnWt);
    assert(optimizerStatus != Optimizer_soln_status::optimal ||
            fabs(static_cast<double>(optimizerLB.as_double()) - static_cast<double>(optimizerSolnWt)) <= absGap ||
           // Check for precision errors
           optimizerSolnWt > 1ull << 53 ||
           optimizerLB >  WeightEstimate(false, 1ull << 53, 0));
    log(1, "c Optimizer solution cost = ", optimizerSolnWt,
        " lower bound = ", optimizerLB, '\n');
    log_if(optimizerStatus == Optimizer_soln_status::optimal, 1,
           "c Optimizer found optimal solution\n");
    log(1, "c after Optimizer bnds: LB = ", LB(), " UB = ", UB(),
        " GAP = ", WeightEstimate(UB()) - LB(), '\n');

    // now check the optimizer soln and extend it to a full model using the sat
    // solver (note seed_equivalence feeds optimizer with the sat solver's clauses,
    // so some variables might have been eliminated by the sat solver. Hence, we
    // have to extend the optimizer solution to include those variables.

    Assumps assumps(satsolver, bvars, summations);
    // assumps.init(extract_NonCoreBvars(optimizerSoln));
    assumps.init(optimizerSoln);

    vector<Lit> conflict;
    auto val = satsolver->solve(assumps.vec(), conflict);
    if (val == l_False) {
      cout << "c ERROR optimizer had full model but returned unsat "
              "solution"<< std::endl;
      return false;
    } else if (val == l_Undef) {
      cout << "c ERROR optimizer had full model but sat solver could not "
              " verify its solution"<< std::endl;
      return false;
    } else {
      updateUB();
      if (check_termination("Optimizer model"))
        return true;
      else
        return false;
    }
  }
  return false;
}

bool MaxSolver::solve_lsu() {
  if (theWcnf->is_unweighted())
    return (solve_unwt_lsu());
  else
    return (solve_wt_lsu());
}

bool MaxSolver::solve_unwt_lsu() {
  log(1, "c solving unweighted lsu\n");
  vector<Lit> core_lits = bvars.getCoreLits();
  if (core_lits.size() <= 1) {
    log(1, "c solve_unwt_lsu called with fewer than 2 lits\n");
    return false;  // let regular processing handle this case
  } else {
    // Edgar changes:
    // auto unit_wt = bvars.wt(core_lits[0]);
    auto unit_wt = bvars.wt_core(core_lits[0]);
    // vbars.wt(core_lits[0]) is returning 0. Because for
    // // some reason core_lits[0] is not considered a core lit.
    // Edgar changes end
    SumManager sumMng{bvars, this, muser, satsolver};
    SortNet sn{sumMng, core_lits, unit_wt};
    const auto& oLits = sn.getOutputs();
    Assumps assumps(satsolver, bvars, &sumMng);
    vector<Lit> conflict;
    double time_remaining = params.lsu_unwt_cpu;
    double slv_start_time = cpuTime();
    double slv_stop_time{}, solve_time{};
    lbool val;
    log(1, "c unwt lsu initial UB = ", UB(), '\n');
    assert(UB() / unit_wt >= 1);
    assumps.init(vector<Lit>{~oLits[(UB() / unit_wt) - 1]});

    while ((val = satsolver->solveBudget(assumps.vec(), conflict,
                                         time_remaining)) == l_True) {
      slv_stop_time = cpuTime();
      solve_time = slv_stop_time - slv_start_time;
      slv_start_time = slv_stop_time;
      time_remaining -= solve_time;
      updateUB();
      log(1, "c solve_unwt_lsu found new UB: ", UB(), '\n');
      if (check_termination("solve_unwt_lsu")) return true;
      assert(UB() / unit_wt >= 1);
      assumps.init(vector<Lit>{~oLits[(UB() / unit_wt) - 1]});

      // going forward we can block all solutions with cost > UB note
      // oLits are zero index based so the UB()/unit_wt index is the
      // output that represents a value that is one unit_wt greater
      // than UB(). Also because we found a new lower UB. UB()/unit_wt
      assert(static_cast<size_t>(UB() / unit_wt) < oLits.size());
      satsolver->addClause(~oLits[(UB() / unit_wt)]);
    }
    if (val == l_False) {
      updateLB(WeightEstimate(UB()));
      if (check_termination("solve_unwt_lsu")) return true;
    }
  }
  return false;
}

bool MaxSolver::solve_wt_lsu() {
  log(1, "c solving weighted lsu\n");
  vector<Lit> core_lits = bvars.getCoreLits();
  if (core_lits.size() < 2) {
    log(1, "c solve_wt_lsu called with fewer than 2 lits\n");
    return false;  // let regular processing handle this case
  }

  vector<uint64_t> wts;
  wts.reserve(core_lits.size());
  for (auto l : core_lits) wts.push_back(bvars.wt(l));
  SumManager sumMng{bvars, this, muser, satsolver};
  WtSortNet wtNet{sumMng, core_lits, wts};
  auto oLits = wtNet.getOutputs();
  Assumps assumps(satsolver, bvars, &sumMng);
  vector<Lit> conflict;
  double time_remaining = params.lsu_wt_cpu;
  double slv_start_time = cpuTime();
  double slv_stop_time{}, solve_time{};
  lbool val;

  log(1, "c wt lsu initial UB = ", UB(), '\n');
  // otherwise UB already
  log(1, "c doing coarse refinement\n");
  // Course refinement ensures UB is within some range that is a
  // multiple of wtNet.getUnitWt I.e., it finds a *minimal* K such
  // that (K-1) * unitWt <= UB < K * unitWt. Note that K >= 1 (when
  // it is 1 we have which case we have 0 < UB < unitWt
  auto k = wtNet.lubMultiple(UB());


  // TODO: Not sure if this is a better value for k. But it shouldn't be larger than oLits.size() because of the array access later
  if (k > oLits.size()) {
    log(0, "c WARNING: lubMultiple returned k = ", k, 
        " which exceeds oLits.size() = ", oLits.size(), "; adjusting k\n");
        k = static_cast<int>(oLits.size());
  }
  log(2, "Coarse inital k = ", k);
  log(2, "unit wt = ", wtNet.getUnitWt());

  // we can block solutions of cost > UB
  satsolver->addClause(~oLits[k - 1]);
  vector<Lit> toAssume{wtNet.getNegTares()};
  toAssume.push_back(lit_Undef);
  while (k > 1) {
    // assume UB < (k-1)*unitWt
    toAssume.back() = ~oLits[k - 2];
    assumps.init(toAssume);

    log(2, "assuming ", assumps.vec());
    log(2, "time_remaining ", time_remaining);

    val = satsolver->solveBudget(assumps.vec(), conflict, time_remaining);
    if (val == l_True) {
      slv_stop_time = cpuTime();
      solve_time = slv_stop_time - slv_start_time;
      slv_start_time = slv_stop_time;
      time_remaining -= solve_time;
      updateUB();
      log(1, "c solve_wt_lsu (coarse) found new UB: ", UB(), '\n');
      if (check_termination("solve_wt_lsu (coarse)")) return true;
      k = wtNet.lubMultiple(UB());

      log(2, "next k = ", k);

      satsolver->addClause(~oLits[k - 1]);
    } else
      break;
  }

  log(2, "at end of coarse val = ", val, '\n');

  if (k > 1 && val == l_False) { updateLB(WeightEstimate((k - 1) * wtNet.getUnitWt())); }
  if (check_termination("solve_wt_lsu (coarse)")) return true;

  log(1, "c doing fine refinement\n");
  while (true) {
    assert(k * wtNet.getUnitWt() >= UB());
    uint64_t delta = (k * wtNet.getUnitWt()) - UB();
    // assert(delta > wtNet.getUnitWt);

    log(2, "k = ", k, " UB = ", UB(), " delta = ", delta, '\n');

    auto toAssume_local(wtNet.getTares(delta));
    if (k > 0 && oLits[k-1].x >= 0) toAssume_local.push_back(~oLits[k-1]);
    // toAssume.push_back(~oLits[k - 1]);
    assumps.init(toAssume_local);

    log(2, "k = ", k);
    log(2, "assuming ", assumps.vec());
    log(2, "time_remaining ", time_remaining);

    val = satsolver->solveBudget(assumps.vec(), conflict, time_remaining);
    if (val == l_True) {
      slv_stop_time = cpuTime();
      solve_time = slv_stop_time - slv_start_time;
      slv_start_time = slv_stop_time;
      time_remaining -= solve_time;
      updateUB();
      log(1, "c solve_wt_lsu found new UB: ", UB(), '\n');
      if (check_termination("solve_wt_lsu (fine)")) return true;
    } else
      break;
  }
  if (val == l_False) updateLB(WeightEstimate(UB()));
  if (check_termination("solve_wt_lsu (fine)")) return true;
  return false;
}

void MaxSolver::disjointPhase(double time_limit) {
  Assumps assumps(satsolver, bvars, summations);
  size_t len{0};
  uint64_t lb_weight{0};
  dsjnt_cores.clear();
  log(1, "c Disjoint Phase\n");
  // don't turn off mus minimizing during disjoint phase.
  auto save_mus_red_rate = params.mus_min_red;
  params.mus_min_red = -1;

  double beginTime = cpuTime();
  /*// at this stage the greedy solver has input and learnt cores of the
  // theory via seeding. We don't want disjoint to rediscover these,
  // initialize the assumed true softs with a greedy_solution.
  // As added effect, if the greedy solver respect the mutex constraints
  // then disjointPhase will always use assumptions respecting the mutexes.

  // Must return a solution.
  auto greedy_solution = greedySoln(true);
  assumps.init(greedy_solution, CoreType::cores);*/
  assumps.allSoftsTrue();

  if (params.sort_assumps == 1)
    assumps.sort(blit_gt);
  else if (params.sort_assumps == 2)
    assumps.sort(blit_lt);

  vector<Lit> conflict;
  double slv_start_time = beginTime;
  double time_remaining = time_limit;
  double time_limit_all_but_first_core = params.dsjnt_cpu_per_core;
  if (time_remaining != params.noLimit) {
    if (time_limit_all_but_first_core == params.noLimit)
      time_limit_all_but_first_core = time_remaining;
    else
      time_limit_all_but_first_core =
          std::min(time_remaining, time_limit_all_but_first_core);
  }

  lbool val;
  // while (
  //     (val = satsolve_min(assumps, conflict,
  //                         num == 0 ? params.noLimit :
  //                         params.dsjnt_cpu_per_core,
  //                         params.dsjnt_mus_cpu_lim)) == l_False) {
  while (
      (val = satsolve_min(
           assumps, conflict,
           dsjnt_cores.empty() ? time_remaining : time_limit_all_but_first_core,
           params.dsjnt_mus_cpu_lim)) == l_False) {
    double new_slv_start_time = cpuTime();
    double solve_time = new_slv_start_time - slv_start_time;
    slv_start_time = new_slv_start_time;

    if (time_remaining != params.noLimit) {
      time_remaining -= solve_time;
      if (time_remaining < 0) break;
      time_limit_all_but_first_core =
          std::min(time_remaining, time_limit_all_but_first_core);
    }
    if (params.verbosity > 1) {
      cout << "c Disjoint Conflict size = " << conflict.size() << "\n";
      if (params.verbosity > 2) cout << "c conflict = " << conflict << "\n";
      // cout << "c assumption = " << assumps << "\n";
    }
    // Must remove assumptions now that we are adding forced negated bvars
    assumps.update(conflict, true);
    // if (params.verbosity > 1) {
    //   cout << "c Disjoint Conflict size = " << conflict.size() << "\n";
    //   if (params.verbosity > 2) cout << "c conflict = " << conflict << "\n";
    //   cout << "c assumption = " << assumps << "\n";
    // }
    len += conflict.size();
    uint64_t min_wt{UINT64_MAX};
    for (auto b : conflict)
      if (bvars.wt(b) < min_wt) min_wt = bvars.wt(b);
    lb_weight += min_wt;
    // finally store the disjoint core
    dsjnt_cores.push_back(std::move(conflict));
  }

  // restore mus reduction rate requirement
  params.mus_min_red = save_mus_red_rate;

  // update Bounds (only UB could have changed)
  if (val == l_True) { updateUB(); }
  // updateLB(lb_weight);

  if (params.verbosity > 0) {
    cout << "c Dsjnt: #Cores " << dsjnt_cores.size() << " with total weight "
         << lb_weight << " LB " << LB() << " UB "
         << UB() << "\n";
    if (!dsjnt_cores.empty()) {
      cout << "c Dsjnt: Avg Core Size "
           << fix4_fmt(!dsjnt_cores.empty()
                           ? static_cast<double>(len) / static_cast<double>(dsjnt_cores.size())
                           : 0)
           << "\n";
      cout << "c Dsjnt: Time " << time_fmt(cpuTime() - beginTime) << "\n";
    }
  }
}

vector<Lit> MaxSolver::extract_costBoundinglits(const vector<Lit>& soln) const {
  // assuming unvalued non-cores bvars and summation outputs bounds
  // cost of sat model
  vector<Lit> cblits;
  for (auto l : soln)
    if (satsolver->fixedValue(l) == l_Undef &&
        (bvars.isNonCore(l) || summations->isSoutput(l)))
      cblits.push_back(l);
  return cblits;
}

vector<Lit> MaxSolver::extract_NonCoreBvars(const vector<Lit>& soln) const {
  vector<Lit> ncBlits;
  for (auto l : soln)
    if (satsolver->fixedValue(l) == l_Undef && bvars.isNonCore(l))
      ncBlits.push_back(l);
  return ncBlits;
}

vector<Lit> MaxSolver::extract_UnValued(const vector<Lit>& soln) const {
  vector<Lit> ncBvars;
  for (auto l : soln)
    if (satsolver->fixedValue(l) == l_Undef) ncBvars.push_back(l);
  return ncBvars;
}

bool MaxSolver::any_forced_false(const vector<Lit>& soln) const {
  for (auto l : soln)
    if (satsolver->fixedValue(l) == l_False) return true;
  return false;
}

bool MaxSolver::all_bvars(const vector<Lit>& soln) const {
  for (auto l : soln)
    if (!bvars.isBvar(l)) return false;
  return true;
}

bool MaxSolver::allClausesSeeded_maxsat() {
  auto n_optimizer = optimizerAddNewForcedBvars();
  n_optimizer += optimizerAddNewClauses();
  log_if(n_optimizer > 0, 1, "c Initial solve: add to Optimizer ", n_optimizer,
         " constraints\n");

  vector<Lit> optimizerSoln;
  std::pair<WeightEstimate, Optimizer_soln_status> optimizer_ret =
      optimizer->solveBudget(optimizerSoln, 0, params.all_seeded_first_optimizer_cpu, Optimizer_callback_type::stop_less_than_ub);
  WeightEstimate optimizerLB = optimizer_ret.first;
  Optimizer_soln_status optimizerStatus = optimizer_ret.second;

  if (optimizerStatus != Optimizer_soln_status::optimal) {
    if (optimizerStatus == Optimizer_soln_status::feasible) {
      // use best feasible model to update bounds note that the
      // optimizerLB == the cost of the model it returns is not a global
      // lower bound as it is only a feasible solution.  It is however
      // an upper bound
      assert(optimizerLB != InvalidEstimate);
      auto optimizerSolnWt = getWtOfBvars(optimizerSoln);
      reportOptimizer(optimizerLB, optimizerSolnWt);
      log(1, "c allClausesSeeded first trial Optimizer run solution cost =",
          optimizerSolnWt, '\n');
      // now check the optimizer soln and extend it to a full model using
      // the sat solver.
      Assumps assumps(satsolver, bvars, summations);
      assumps.init(optimizerSoln);
      // assumps.init(extract_NonCoreBvars(optimizerSoln));

      vector<Lit> conflict;
      auto val = satsolver->solve(assumps.vec(), conflict);
      if (val == l_False) {
        cout << "c ERROR optimizer had full model but returned unsat "
                "solution\n";
      } else if (val == l_Undef) {
        cout << "c ERROR optimizer had full model but sat solver could not "
                " verify its solution\n";
      } else {
        updateUB();
        if (check_termination("Optimizer model")) return true;
      }
    }

    // now compute abstractions (also in two phases)
    summations->compute_abstraction(params.all_seeded_first_abs_cpu);
    if (haveUBModel && check_termination("building summations")) return true;
    // get a bunch of new cores to generate a better abstraction
    // for 2nd (more agressive attempt at abstraction).
    params.abstract_greedy_cores = 0;
    if (get_greedy_conflicts(
            params.seed_all_cpu,
            params.max_cores_before_optimizer + static_cast<int>(optimizerClauses.size())))
      return true;

    params.conflicts_from_ub = 2;
    get_ub_conflicts(params.max_cpu_before_optimizer);
    if (check_termination("conflicts from UB model")) return true;

    // compute abstraction requesting all vars be grouped into one
    // cluster
    summations->compute_abstraction(params.all_seeded_2nd_abs_cpu, true);
    if (haveUBModel && check_termination("building summations")) return true;

    // Add new units but not new touts to optimizer
    n_optimizer = optimizerAddNewForcedBvars();
    n_optimizer += optimizerAddNewClauses();

    if (params.verbosity > 0 && n_optimizer > 0)
      cout << "c Updated Optimizer model: add to Optimizer " << n_optimizer
           << "  constraints\n";

    // now try optimizer again
    optimizerSoln.clear();
    std::pair<WeightEstimate, Optimizer_soln_status> optimizer_ret_local = optimizer->solve(optimizerSoln, 0, Optimizer_callback_type::stop_less_than_ub);
    optimizerLB = optimizer_ret_local.first;
    optimizerStatus = optimizer_ret_local.second;

    if (optimizerStatus != Optimizer_soln_status::optimal)
      printErrorAndExit(
          "c Optimizer::solve() (second run) failed find optimal in "
          "allClausesSeeded");
  }

  if (any_forced_false(optimizerSoln))
    printErrorAndExit("c ERROR optimizer had full model returned false literal");

  auto optimizerSolnWt = getWtOfBvars(optimizerSoln);  // solution cost is UB
  reportOptimizer(optimizerLB, optimizerSolnWt);
  log(1, "c Optimizer solution cost = ", optimizerSolnWt,
      " lower bound = ", optimizerLB, '\n');
  log_if(optimizerStatus == Optimizer_soln_status::optimal, 1,
         "c Optimizer found optimal solution\n");

  if (optimizerLB != InvalidEstimate) updateLB(optimizerLB);

  // we might already have an optimal model check that first before
  // extending optimizer's solution to a model.
  if (haveUBModel && check_termination("LB >= UB")) return true;

  // now check the optimizer soln and extend it to a full model using the sat
  // solver (note seed_equivalence feeds optimizer with the sat solver's clauses,
  // so some variables might have been eliminated by the sat solver. Hence, we
  // have to extend the optimizer solution to include those variables.

  Assumps assumps(satsolver, bvars, summations);
  assumps.init(optimizerSoln);
  // assumps.init(extract_NonCoreBvars(optimizerSoln));

  vector<Lit> conflict;
  auto val = satsolver->solve(assumps.vec(), conflict);
  if (val == l_False) {
    cout << "c ERROR optimizer had full model but returned unsat "
            "solution\n";
  } else if (val == l_Undef) {
    cout << "c ERROR optimizer had full model but sat solver could not "
            " verify its solution\n";
  } else {
    updateUB();
    if (!check_termination("Optimizer model"))
      cout << "c ERROR optimizer had full model but returned non-optimal"
              " solution\n";
    else
      return true;
  }
  return false;
}

bool MaxSolver::iteration_is_bad(const WeightEstimate &desired_delta, const WeightEstimate &delta,
                                 const WeightEstimate& gap) const {
  if (params.optimizer == "scip_exact")
    return delta <= desired_delta && delta.as_double() <= gap.as_double() * 0.25;
  else
    return delta.as_double() <= desired_delta.as_double() && delta.as_double() <= gap.as_double() * 0.25;
}

bool MaxSolver::do_abstraction() const {
  // based on progress so far decide whether or not to do abstraction
  // A finite state controller for this should be considered.
  auto iter = track_abs_triggers.deltas.size();
  bool this_iteration_bad = iteration_is_bad(
      iter == 1 ? WeightEstimate(params.initial_abstract_gap) : WeightEstimate(params.abstract_gap),
      track_abs_triggers.deltas.back(), track_abs_triggers.gaps.back());
  log(1, "c LP Bound delta = ", track_abs_triggers.deltas.back(),
      " ub-lb gap = ", track_abs_triggers.gaps.back(), " this iteration is",
      this_iteration_bad ? " bad." : " good.", '\n');

  if (iter == 1)
    // first iteration measures effectiveness of disjoint phase and seeding.
    // so if that is bad do abstraction.
    // if second iteration is bad this indicates that post disjoint
    // cores were not effective so do abstraction.
    return this_iteration_bad;
  // if this iteration is not bad don't do abstraction
  if (!this_iteration_bad) return false;

  // on bad iterations do abstractions if we have a small number of clauses.
  if (theWcnf->nSofts() <= static_cast<size_t>(params.lsu_max_vars))
    return true;

  // this iteration is bad. If prior iteration wasn't bad we wait for
  // two bad iterations.  But don't consider prior iteration good if
  // it was generated by an abstraction.

  // an iteration is the result of abstraction if abstraction occured during
  // the previous iteration
  bool prev_iteration_from_abstraction =
      (track_abs_triggers.did_abstraction.size() > 2) &&
      *(track_abs_triggers.did_abstraction.end() - 3);
  bool prev_iteration_good = !prev_iteration_from_abstraction &&
      !iteration_is_bad(WeightEstimate(params.abstract_gap),
                        *(track_abs_triggers.deltas.end() - 2),
                        *(track_abs_triggers.gaps.end() - 2));
  log(1, "c previous iteration was ", prev_iteration_good ? "good." : "bad.",
      '\n');
  return !prev_iteration_good;
}

void MaxSolver::seqOfSAT_maxsat() {
  vector<Lit> optimizerSoln;
  vector<Lit> conflict;
  // for lp relaxation
  vector<double> lp_solvals;
  vector<double> lp_redvals;
  vector<Var> optimizer_vars;
  WeightEstimate lp_objval{0, 0};
  WeightEstimate lp_delta{0, 0};
  WeightEstimate prev_lp_bnd{0, 0};
  // for loop control
  int iteration{-1};
  int n_abs{};
  uint64_t prev_optimizer_solution_obj{};
  bool optimizer_found_optimum{false};

  while (true) {
    log(1, "c **********Iter: ", ++iteration,
        " Elapsed Time = ", time_fmt(cpuTime() - globalStartTime), '\n');
    // update Optimizer and LP model
    int new_optimizer_constraints{0};
    bool have_lp_soln{false};

    new_optimizer_constraints += optimizerAddNewForcedBvars();
    new_optimizer_constraints += optimizerAddNewClauses();

    // Try LP reduced cost fixing before calling optimizer.
    if (params.lp_harden) {
      prev_lp_bnd = (lp_objval != InvalidEstimate) ? lp_objval : WeightEstimate(0, 0);
      lp_objval =
          optimizer->solve_lp_relaxation(lp_solvals, lp_redvals, optimizer_vars);
      have_lp_soln = lp_objval  != InvalidEstimate;
      lp_delta = (lp_objval  != InvalidEstimate) ? lp_objval - prev_lp_bnd : WeightEstimate{0, 0};

      if (have_lp_soln && lp_objval > WeightEstimate{0, 0})
        if (tryHarden_with_lp_soln(lp_objval, lp_redvals, optimizer_vars)) {
          new_optimizer_constraints += optimizerAddNewForcedBvars();
          if (check_termination("LP-Bound == UB")) return;
        }
    }

    // Solve Optimizer model and update Bounds.
    // Optimizer solve is dependent on what upper bound is passed.
    //       Optimizer will terminate on finding any feasible solution
    //       with cost < the upper bound. So passing zero forces
    //       Optimizer to find an optimal solution.
    //
    // If the previous solve found an optimal solution to its current
    // model or there was no prior solve, or the optimizer model
    // has been improved (which must increase its cost) then stop
    // optimizer when it finds a better model than the current UB
    // model. Since we are aborting on non-optimal solutions we
    // could have a sequence of non-optimal Optimizer solutions that
    // satisfy the SAT model.  In this case we want to ensure that
    // when Optimizer is called again it returns a better model than the
    // last time...to prevent cycling
    uint64_t optimizer_UB;
    if (optimizer_found_optimum || prev_optimizer_solution_obj == 0 ||
        new_optimizer_constraints)
      optimizer_UB = UB();
    else
      optimizer_UB = min(prev_optimizer_solution_obj, UB());

    std::pair<WeightEstimate, Optimizer_soln_status> optimizer_ret =
        optimizer->solve(optimizerSoln, optimizer_UB, Optimizer_callback_type::stop_less_than_ub);
    WeightEstimate optimizerLB = optimizer_ret.first;
    Optimizer_soln_status optimizerStatus = optimizer_ret.second;
    if (optimizerStatus != Optimizer_soln_status::feasible &&
        optimizerStatus != Optimizer_soln_status::optimal) {
      printErrorAndExit("c ERROR: Optimizer::solve() failed");
    }

    if(lp_objval != InvalidEstimate && lp_objval > optimizerLB)
      updateLB(lp_objval);
    else
      updateLB(optimizerLB);

    auto optimizerSolnWt = getWtOfBvars(optimizerSoln);
    prev_optimizer_solution_obj = optimizerSolnWt;
    reportOptimizer(optimizerLB, optimizerSolnWt);
    optimizer_found_optimum = optimizerStatus == Optimizer_soln_status::optimal;
    log(1, "c Optimizer solution cost = ", optimizerSolnWt,
        " lower bound = ", optimizerLB, '\n');
    log_if(optimizer_found_optimum, 1,
           "c Optimizer found optimal solution to its current model", '\n');
    log(1, "c after Optimizer bnds: LB = ", LB(), " UB = ", UB(),
        " GAP =", LB().abs_diff(UB()), '\n');
    if (check_termination("LB >= UB")) return;

    // Check to see if we need to abstract the b-vars

    if (params.abstract) {
      if (!have_lp_soln) {
        prev_lp_bnd = (lp_objval != InvalidEstimate) ? lp_objval : WeightEstimate(0, 0);;
        lp_objval =
            optimizer->solve_lp_relaxation(lp_solvals, lp_redvals, optimizer_vars);
        have_lp_soln = lp_objval != InvalidEstimate;
        lp_delta = (lp_objval != InvalidEstimate) ? lp_objval - prev_lp_bnd : WeightEstimate(0, 0);
      }
      if (lp_objval > WeightEstimate(0, 0)) {
        track_abs_triggers.n_constraints.push_back(new_optimizer_constraints);
        track_abs_triggers.deltas.push_back(lp_delta);
        track_abs_triggers.gaps.push_back(params.optimizer == "scip_exact" ? WeightEstimate(UB()) - LB() : WeightEstimate(static_cast<long double>(UB())) - LB());
        track_abs_triggers.did_abstraction.push_back(false);
        if (do_abstraction()) {
          track_abs_triggers.did_abstraction.back() = true;
          double tb{params.abs_cpu};
          if (n_abs > 1) tb *= 2;
          if (n_abs > 2) tb *= 3;
          // do full abstraction if we have a small number of softs.
          summations->compute_abstraction(
              tb,
              theWcnf->nSofts() <= static_cast<size_t>(params.lsu_max_vars));

          if (haveUBModel && check_termination("building summations")) return;
          ++n_abs;
        } else if (iteration_is_bad(WeightEstimate(params.abstract_gap), lp_delta,
                                     LB().abs_diff(params.optimizer == "scip_exact"? UB() : static_cast<long double>(UB()))) &&
                   !summations->all_summations_exhausted()) {
          summations->exhaust_top_level();
        }
      }
    }

    // Got Optimizer solution and perhaps abstraction. No collect cores
    // from Optimizer soln subject to resource limits
    auto optimizer_iter_max_time = cpuTime() + params.max_cpu_before_optimizer;
    int max_cores_remaining = params.max_cores_before_optimizer;

    // generate conflicts from optimizer solution
    log(1, "c finding conflicts from optimizer solution\n");
    if (get_optimizer_conflicts(optimizerSoln, 'c', optimizer_iter_max_time,
                            max_cores_remaining))
      return;

    // generate conflicts from greedy solutions.
    max_cores_remaining = static_cast<int>(params.max_cores_before_optimizer - optimizerClauses.size());
    if (max_cores_remaining > 0 && cpuTime() < optimizer_iter_max_time)
      if (get_greedy_conflicts(optimizer_iter_max_time, max_cores_remaining))
        return;

    // generate conflicts from other optimizer solutions
    // from optimizer
    max_cores_remaining = static_cast<int>(params.max_cores_before_optimizer - optimizerClauses.size());
    if (max_cores_remaining > 0 && cpuTime() < optimizer_iter_max_time) {
      auto gap = static_cast<long double>(max(UB(), optimizerSolnWt) - min(UB(), optimizerSolnWt)) - absGap;
      if (get_populate_conflicts(optimizer_iter_max_time, max_cores_remaining,
                                 gap <= absGap ? 0.0 : gap))
        return;
    }

    // if necessary and possible   .. get conflicts from new UB
    max_cores_remaining = static_cast<int>(params.max_cores_before_optimizer - optimizerClauses.size());
    if (max_cores_remaining > 0 && cpuTime() < optimizer_iter_max_time)
      if (get_ub_conflicts(optimizer_iter_max_time)) return;
  }
}

bool MaxSolver::get_optimizer_conflicts(const vector<Lit>& optimizerSoln, char type,
                                    double timeout, int max_cores) {
  // Input optimizer solution and number of conflicts accumulated since Optimizer
  // called. Return true if we found an optimal solution. I.e., one with cost
  // equal to LB() that is SAT.  If not optimal solution but is SAT update
  // upper bound If UNSAT generate some conflicts to criticize this optimizer
  // solution. But check first to ensure that we don't have a conflict already
  // criticizing this solution.
  if (params.verbosity > 1)
    cout << "c get_optimizer_conflict processing "
         << (type == 'p' ? "populated " : "optimizer") << "solution of cost "
         << getWtOfBvars(optimizerSoln) << "\n";

  // compute conflict from abstract soln if requested
  bool found_abstract_solution{false};
  int n_conf{0};
  if (params.abstract_optimizer_cores) {
    auto absoptimizerSoln = abstractSolution(optimizerSoln);
    if (!absoptimizerSoln.empty()) {
      n_conf = get_seq_of_conflicts(
          absoptimizerSoln,
          optimizerClauses.empty() ? params.noLimit : params.optcores_cpu_per,
          params.optcores_cpu_per, timeout, max_cores);
      found_abstract_solution = n_conf > 0;
      if (check_termination(type == 'p' ? "abstract populated Optimizer model"
                                        : "abstract Optimizer model"))
        return true;
      if ((type != 'p' || params.verbosity > 1) && params.verbosity > 0 &&
          n_conf > 0)
        cout << "c Optimizer abstract solution yielded " << n_conf
             << " new conflicts\n";
    }
  }

  max_cores -= n_conf;
  if (!optimizerClauses.empty() && (max_cores <= 0 || cpuTime() > timeout))
    return false;

  if (!found_abstract_solution || params.abstract_optimizer_cores > 1) {
    n_conf = get_seq_of_conflicts(optimizerSoln,
                                  (optimizerClauses.empty()
                                       ? params.noLimit
                                       : params.optcores_cpu_per),
                                  params.optcores_cpu_per, timeout, max_cores);
    if (check_termination(type == 'p' ? "populated Optimizer model"
                                      : "Optimizer model"))
      return true;
    if ((type != 'p' || params.verbosity > 1) && params.verbosity > 0 &&
        n_conf > 0)
      cout << "c Optimizer concrete solution yielded " << n_conf
           << " new conflicts\n";
  }
  return false;
}

bool MaxSolver::get_greedy_conflicts(double timeout, int max_cores) {
  // accumulate more conflicts for Optimizer by criticizing sequence of greedy
  // solutions.
  int iter{0};
  int total_c_conflicts{0};
  int total_a_conflicts{0};
  if (params.verbosity > 0) cout << "c finding conflicts from greedy\n";

  while (true) {
    // Don't need to use greedy and don't need a solution
    // if no new solution is available
    if (max_cores <= 0 || cpuTime() > timeout) break;
    int n_conf = 0;
    bool iteration_succ = false;

    auto greedy_solution = greedySoln(false);
    ++iter;
    if (greedy_solution.empty()) break;
    if (params.verbosity > 1) cout << "c Greedy Solution # " << iter << "\n";

    if (params.abstract_greedy_cores != 1) {
      n_conf =
          get_seq_of_conflicts(greedy_solution, params.optcores_cpu_per,
                               params.optcores_cpu_per, timeout, max_cores);
      max_cores -= n_conf;
      total_c_conflicts += n_conf;
      iteration_succ |= n_conf > 0;
      if (check_termination("concrete greedy soln")) return true;
      if (params.verbosity > 1)
        cout << "c Greedy concrete solution yielded " << n_conf
             << " new conflicts\n";
    }

    if (max_cores <= 0 || cpuTime() >= timeout) break;

    if (params.abstract_greedy_cores) {
      auto absgreedysoln = abstractSolution(greedy_solution);
      if (!absgreedysoln.empty()) {
        n_conf =
            get_seq_of_conflicts(absgreedysoln, params.optcores_cpu_per,
                                 params.optcores_cpu_per, timeout, max_cores);
        max_cores -= n_conf;
        total_a_conflicts += n_conf;
        iteration_succ |= n_conf > 0;
        if (check_termination("abstract greedy soln")) return true;
        if (params.verbosity > 1)
          cout << "c Greedy abstract solution yielded " << n_conf
               << " new conflicts\n";
      }
    }
    if (!iteration_succ) break;
  }
  if (params.verbosity > 0)
    cout << "c Greedy: iters=" << iter
         << " concrete conflicts=" << total_c_conflicts
         << " abstract conflicts=" << total_a_conflicts << "\n";

  return false;
}

bool MaxSolver::assumps_are_blocked(const vector<Lit>& assumps) {
  // check if soln falsifies an already found clause. If it does then
  // the solution is already blocked so there is no need to generate
  // new conflicts from it.
  /*  vector<Lit> true_lits;
    vector<Lit> tinputs;
    vector<bool> mxes_seen(theWcnf->n_mxes(), false);
    for (auto l : soln) {
      if (bvars.isCore(l))
        if (summations->isSinput(l))
          tinputs.push_back(l);
        else if (bvars.inCoreMx(l) && !mxes_seen[bvars.getMxNum(l)]) {
          mxes_seen[bvars.getMxNum(l)] = true;
          if (summations->isSinput(bvars.getMxDLit(l)))
            tinputs.push_back(bvars.getMxDLit(l));
        } else
          true_lits.push_back(l);
    }
    summations->add_true_touts(tinputs, true_lits);*/

  vector<Lit> a(assumps);
  std::sort(a.begin(), a.end());
  auto is_falsified_by_assumps = [&](Lit l) {
    return std::binary_search(a.begin(), a.end(), ~l);
  };
  for (auto cls : optimizerClauses)
    if (std::all_of(cls.begin(), cls.end(), is_falsified_by_assumps)) {
      if (params.verbosity > 1)
        cout << "c assumptions are blocked by previous clause\n";
      return true;
    }

  return false;
}

vector<Lit> MaxSolver::abstractSolution(const vector<Lit>& concrete_soln) {
  // replace concreteSoln with abstract one, return empty vector if
  // abstraction not possible.
  // Code no longer works with non-encoded mutexes. Currently Wcnf
  // encodes all mutexes it finds so unless non-encoded mutexes are
  // restored this should not be a problem.

  if (!summations->summations_active())
    // no abstraction possible
    return vector<Lit>{};

  vector<int> sum_n_true_inputs(summations->nb_summations(), 0);
  vector<char> sum_present(summations->nb_summations(), false);
  bool can_abstract{false};

  vector<Lit> abs_soln(concrete_soln);
  for (auto l : abs_soln)
    if (summations->isSinput(l)) {
      can_abstract = true;
      sum_present[summations->get_Sinput_idx(l)] = true;
      if (bvars.isCore(l))
        sum_n_true_inputs[summations->get_Sinput_idx(l)] += 1;
    }

  if (!can_abstract) return vector<Lit>{};

  auto e = std::remove_if(abs_soln.begin(), abs_soln.end(),
                          [&](Lit l) { return summations->isSinput(l); });
  abs_soln.erase(e, abs_soln.end());

  for (int tidx = 0; tidx < static_cast<int>(sum_present.size()); tidx++)
    if (sum_present[tidx]) {
      int n_true =
          std::max(sum_n_true_inputs[tidx], summations->get_n_true_outs(tidx));
      Lit nxt_out = summations->get_next_Soutput(tidx, n_true);
      if (n_true > 0) {
        while (nxt_out != lit_Undef &&
               satsolver->fixedValue(nxt_out) != l_Undef)
          nxt_out = summations->get_next_Soutput(tidx, ++n_true);
        if (nxt_out != lit_Undef) abs_soln.push_back(~nxt_out);
      } else {
        for (auto l : summations->get_ilits_from_sidx(tidx))
          abs_soln.push_back(~l);
      }
    }
  return abs_soln;
}

bool MaxSolver::tryHarden_with_lp_soln(const WeightEstimate lp_objval,
                                       vector<double>& lp_redvals,
                                       vector<Var>& optimizer_vars) {
  // Try to harden some of the soft clauses with information
  // obtained from an lp solve.

  int hardened_softs_count{n_softs_forced_hard};
  int falsified_softs_count{n_softs_forced_false};
  int hardened_not_in_optimizer_count{n_softs_forced_hard_not_in_optimizer};
  int ovars_made_true_count{n_ovars_forced_true};
  int ovars_made_false_count{n_ovars_forced_false};
  int touts_made_true_count{n_touts_forced_true};
  int touts_made_false_count{n_touts_forced_false};

  bool some_forced{false};

  updateLB(lp_objval);

  if (params.optimizer == "scip_exact") {
    if (LB().abs_diff(UB()).as_double() <= absGap || LB() > WeightEstimate(UB()) + absGap) return some_forced;
    if (lp_objval + bvars.maxWt() + 0.01 < WeightEstimate(UB())) return some_forced;
  } else {
    if (fabs(LB().as_double() - static_cast<long double>(UB())) <= absGap
      || LB().as_double() > static_cast<long double>(UB()) + absGap) return some_forced;
    if (lp_objval.as_double() + static_cast<long double>(bvars.maxWt()) + 0.01 < static_cast<long double>(UB())) return some_forced;
  }

  for (auto blit : bvars.getCoreLits()) {
    if (sign(blit)) cout << "c ERROR blits not all positive!\n";
    if (satsolver->fixedValue(blit) != l_Undef || optimizer->lit_in_optimizer(blit))
      continue;

    auto can_harden = false;
    if (params.optimizer == "scip_exact") {
      if (lp_objval + bvars.wt(blit) > WeightEstimate(UB(), 0.01) || ((lp_objval + bvars.wt(blit)).abs_diff(UB()).as_double() < 0.001 && UBmodel[var(blit)] == l_False))
        can_harden = true;
    } else {
      if (lp_objval.as_double() + static_cast<long double>(bvars.wt(blit)) > static_cast<long double>(UB()) + 0.01 ||
        (fabs(lp_objval.as_double() + static_cast<long double>(bvars.wt(blit)) - static_cast<long double>(UB())) < 0.001 &&
         UBmodel[var(blit)] == l_False))
        can_harden = true;
    }

    if (can_harden) {
      satsolver->addClause(~blit);
      ++n_softs_forced_hard_not_in_optimizer;
    }
  }

  for (size_t i = 0; i < optimizer_vars.size() && params.lp_harden_reduced; i++) {
    Var v = optimizer_vars[i];
    if (satsolver->fixedValue(v) != l_Undef) { continue; }
    if (lp_redvals[i] > 0) {
      // var true incurs cost
      if (lp_objval.as_double() + lp_redvals[i] > static_cast<long double>(UB()) + 0.01 ||
          (fabs(lp_objval.as_double() + lp_redvals[i] - static_cast<long double>(UB())) < 0.001 &&
           UBmodel[v] == l_False)) {
        // Lp is subject to rounding error. Greater than UB if gt by at least
        // 0.01 equal to UB if within 0.001
        //
        // if we make blit true we must incur cost >= UB. If cost >
        // UB force it false. If cost == UB and blit is false in UB
        // model (the corresponding soft is true in the UB model)
        // we can also force it false---no need to consider models
        // with it true as they can't be better than the UB model.
        satsolver->addClause(~mkLit(v));
        if (bvars.isBvar(v))
          ++n_softs_forced_hard;
        else if (summations->isSoutput(v))
          ++n_touts_forced_false;
        else
          ++n_ovars_forced_false;
        some_forced = true;
      }
    } else if (lp_redvals[i] < 0) {
      // var should be at its upper bound
      if (lp_objval.as_double() - lp_redvals[i] > static_cast<long double>(UB()) + 0.01 ||
          (fabs(lp_objval.as_double() - static_cast<long double>(UB()) - lp_redvals[i]) < 0.001 &&
           UBmodel[v] == l_True)) {
        satsolver->addClause(mkLit(v));
        if (bvars.isBvar(v))
          ++n_softs_forced_false;
        else if (summations->isSoutput(v))
          ++n_touts_forced_true;
        else
          ++n_ovars_forced_true;
        some_forced = true;
      }
    }
  }

  if (some_forced)
    // forcing via bounds goes beyond the implications of the hard
    // clauses.  So if this happens, previously exhausted summations
    // might no longer be exhausted.
    summations->unset_all_exhaust_flags();

  if (some_forced && params.verbosity) {
    log(1, "c tryharden: softs hardened              ",
        n_softs_forced_hard - hardened_softs_count, '\n');
    log(1, "c tryharden: softs falsified             ",
        n_softs_forced_false - falsified_softs_count, '\n');
    log(1, "c tryharden: softs not in optimizer hardened ",
        n_softs_forced_hard_not_in_optimizer - hardened_not_in_optimizer_count, '\n');
    log(1, "c tryharden: ordinary vars made true     ",
        n_ovars_forced_true - ovars_made_true_count, '\n');
    log(1, "c tryharden: ordinary vars made false    ",
        n_ovars_forced_false - ovars_made_false_count, '\n');
    log(1, "c tryharden: touts  made true            ",
        n_touts_forced_true - touts_made_true_count, '\n');
    log(1, "c tryharden: touts made false            ",
        n_touts_forced_false - touts_made_false_count, '\n');
  }
  /*cout << "blit " << blit;
    if(lp_solvals[i] > 0)
    cout << " weight = " << bvars.wt(blit);
    cout << " LP solval = " << lp_solvals[i]
    << " LP redval = " << lp_redvals[i];
    if(lp_redvals[i] + lp_objval > UB())
    cout << "CAN BE FORCED";
    cout << "\n";*/
  return some_forced;
}

bool MaxSolver::get_ub_conflicts(double timeout) {
  // try reducing UB model---should be a new UB model on which
  // conflicts have not yet been generated before.
  if (!have_new_UB_model || !params.conflicts_from_ub) return false;
  if (params.conflicts_from_ub < 2 &&
      LB().abs_diff(UB()) > WeightEstimate(3 * theWcnf->minSftWt()) && optimizerClauses.size() >= 35)
    return false;
  log(1, "c Finding conflicts from UB", '\n');
  vector<Lit> ub_false, ub_true;  // store true and false b-lits (true and
                                  // false softs in UB-model)
  Assumps assumps(satsolver, bvars, summations);
  auto n_conf = optimizerClauses.size();
  vector<Lit> conflict;

  // init true and false softs in ubmodel
  for (int i = 0; i < static_cast<int>(theWcnf->nSofts()); i++) {
    Lit blit = bvars.litOfCls(i);  // blit = false <==> soft is true
    if (satsolver->fixedValue(blit) == l_Undef) {
      if (UBmodelSofts[i] == l_True)
        ub_true.push_back(~blit);
      else
        ub_false.push_back(blit);
    }
  }

  // try to make false soft clauses true in order of their weight (process
  // from the back)
  auto wtLt = [this](const Lit bx, const Lit by) {
    return bvars.wt(bx) < bvars.wt(by);
  };
  std::sort(ub_false.begin(), ub_false.end(), wtLt);

  log(1, "c UB has ", ub_true.size(), " unforced true softs (false blits) and ",
      ub_false.size(), " unforced false softs (true blits)\n");

  while (!ub_false.empty()) {
    // try to make one more soft clause true in UB-model.
    auto blit = ub_false.back();
    ub_false.pop_back();
    // try to make false soft blit true
    ub_true.push_back(~blit);
    if (satsolver->fixedValue(blit) != l_Undef) continue;
    if (UBmodel[bvars.clsIndex(blit)] == l_True) continue;

    assumps.init(extract_UnValued(ub_true));
    auto val = satsolve_min(assumps, conflict, params.optcores_cpu_per,
                            params.mus_cpu_lim);
    if (val == l_True) {
      log(1, "c get_ub_conflicts found SAT better UB\n");
      updateUB();
      if (check_termination("conflicts from UB model")) return true;
      log(1, "c UB has ", ub_true.size(), " true softs (false blits) and ",
          ub_false.size(), " unforced false softs (true blits)\n");
    } else {
      if (val == l_False) store_optimizer_greedy_cls(conflict);
      ub_true.pop_back();
    }
    if (timeout >= 0 && cpuTime() >= timeout) break;
  }
  have_new_UB_model = false;
  log(1, "c get_ub_conflicts found ", optimizerClauses.size() - n_conf,
      " new conflicts\n");
  return false;
}

int MaxSolver::get_seq_of_conflicts(const vector<Lit>& solution,
                                    double first_core_cpu_lim,
                                    double other_cores_cpu_lim, double timeout,
                                    int max_cores) {
  // Just found a candidate solution (via optimizer or greedy or...)
  // check if the solution satisfies whole theory, and if not generate
  // sequence of conflicts from it. Return number of conflicts found.
  // Solution might contain summation output variables
  Assumps assumps(satsolver, bvars, summations);

  assumps.init(extract_costBoundinglits(solution));
  if (assumps_are_blocked(assumps.vec())) return 0;
  assumps.permute();

  // cout << "get_seq_of_conflicts init soln " << solution << "\n";
  // cout << "get_seq_of_conflicts init assumptions " << assumps.vec() <<
  // "\n";
  vector<Lit> conflict;
  int n_conf{0};
  // cout << "satsolve_min\n";
  while (true) {
    // cout << "get_seq_of_conflicts satsolve. sat_cpu = "
    //      << (n_conf ? other_cores_cpu_lim: first_core_cpu_lim)
    //      << " n_conf = " << n_conf
    //      << " other_cores_cpu_lim = " << other_cores_cpu_lim
    //      << " first_core_cpu_lim = " << first_core_cpu_lim
    //      << " mus_cpu = "
    //      << params.mus_cpu_lim << "\n";

    // cout << "Assumptions " << assumps.vec() << "\n";
    auto val = satsolve_min(
        assumps, conflict, (!n_conf ? first_core_cpu_lim : other_cores_cpu_lim),
        params.mus_cpu_lim);
    // cout << "val: " << val << "\n";
    if (val == l_True) {
      auto w = updateUB();
      if (params.verbosity > 1)
        cout << "c New SAT solution found (get_seq_of_conflicts), cost = " << w
             << "\n";
      // cout << "c UnSat weights = " << unw << "\n";
      // auto wt = checkSolWt(solution);
      return n_conf;
    } else if (val == l_False) {
      ++n_conf;
      --max_cores;
      // cout << "got conflict: " << conflict << "\n";
      store_optimizer_greedy_cls(conflict);
      assumps.update(conflict, true);
    } else
      // timed out
      return n_conf;

    if (max_cores <= 0 || cpuTime() > timeout) return n_conf;
  }
}

bool MaxSolver::get_populate_conflicts(double timeout, int max_cores,
                                       double gap) {
  if (!params.trypop) return false;
  if (params.trypop < 2 && optimizerClauses.size() >= 3500) return false;
  log(1, "c finding conflicts from optimizer populated solutions\n");
  auto n_conf = optimizerClauses.size();
  int nsolns = optimizer->populate(params.optimizer_pop_cpu_lim, gap);
  log(2, "c populate found ", nsolns, " solutions\n");
  auto cores_remaining = max_cores;
  vector<Lit> optimizerSoln;
  for (int i = 0; i < nsolns; i++) {
    optimizer->getPopulatedSolution(i, optimizerSoln);
    if (optimizerSoln.empty()) {
      log(0, "c WARNING Optimizer populate could not find solution\n");
      continue;
    }
    log(2, "c getting conflicts from solution #", i, '\n');
    if (get_optimizer_conflicts(optimizerSoln, 'p', timeout, cores_remaining))
      return true;
    cores_remaining = max_cores - static_cast<int>(optimizerClauses.size() - n_conf);
    if (cores_remaining <= 0 || cpuTime() > timeout) return false;
  }
  log(1, "c populate found ", optimizerClauses.size() - n_conf, " conflicts\n");
  return false;
}

vector<Lit> MaxSolver::getAssumpUpdates(int nSinceOptimizer, vector<Lit>& core) {
  // return a subset of the core to update assumptions. Core should be
  // a conflict returned by trying to see if assumptions are
  // satisfiable...so it will contain only negations of the assumption
  // literals. Uses core for computation---modifies it!
  assert(!(params.coreType == CoreType::cores) || vec_isCore(core));

  switch (params.coreRelaxFn) {
    case CoreRelaxFn::maxoccur:
      return vector<Lit>{maxOccurring(core)};
    case CoreRelaxFn::frac:
      return fracOfCore(nSinceOptimizer, core);
    case CoreRelaxFn::dsjn:
      return core;
    default:
      return vector<Lit>{core[0]};
  }
}

vector<Lit> MaxSolver::fracOfCore(int nSinceOptimizer, vector<Lit>& core) {
  double fracToReturn = params.frac_to_relax;
  int nToReturn{1};
  if (nSinceOptimizer > params.frac_rampup_start) {
    if (nSinceOptimizer < params.frac_rampup_end)
      fracToReturn *= (nSinceOptimizer - params.frac_rampup_start) /
          (1.0 * (params.frac_rampup_end - params.frac_rampup_start));
    nToReturn = ceil(fracToReturn * ((double)core.size()));
  }
  if (nToReturn == 1) return vector<Lit>{maxOccurring(core)};

  // auto maxOccur = [this](Lit l1, Lit l2) { return
  // bLitOccur[bvars.toIndex(l1)] < bLitOccur[bvars.toIndex(l2)]; }; use a
  // heap here instead of fully sorting the vector.
  // std::make_heap(core.begin(), core.end(), maxOccur);
  std::make_heap(core.begin(), core.end(), blit_lt);

  vector<Lit> retVec;
  for (int i = 0; i < nToReturn; i++) {
    retVec.push_back(core.front());
    // std::pop_heap(core.begin(), core.end()-i, maxOccur);
    std::pop_heap(core.begin(), core.end() - i, blit_lt);
  }
  if (params.verbosity > 1)
    cout << "c fracOfCore returns a relaxation of size " << retVec.size()
         << "\n";
  return retVec;
}

Lit MaxSolver::maxOccurring(const vector<Lit>& core) {
  // return literal of core that appears in largest number of accumulated
  // Optimizer clauses
  Lit max = core[0];
  for (auto l : core)
    // if(bLitOccur[bvars.toIndex(l)] > bLitOccur[bvars.toIndex(max)])
    //
    if (blit_gt(l,
                max))  // Note blit_lt(max, l) is not same as blit_gt(l, max)
      max = l;
  return max;
}

void MaxSolver::incrBLitOccurrences(const vector<Lit>& core) {
  // all lits in core should be bvars!
  if (core.size() > static_cast<size_t>(top_freq)) { top_freq = static_cast<int>(core.size()); }
  for (auto l : core) { bLitOccur[bvars.toIndex(l)] += 1; }
}

// TODO: Consider unifying the add clause/add new forced bvar
//      across all solvers (including Optimizer).
//      Perhaps a solver class that Optimizer and SAT derive from.
//
void MaxSolver::optimizerAddCls(vector<Lit>&& cls) {
  // Do I have to loop here to add it to each optimizer?
  optimizer->add_clausal_constraint(cls);
  if (params.verbosity > 2) {
    cout << "c Added clause to Optimizer:\n";
    outputConflict(cls);
  }
}

// TODO Better abstraction to facilitate sharing of unit or other clauses
// between solvers.
//
int MaxSolver::optimizerAddNewForcedBvars() {
  vector<Lit> forced{optimizerNU.new_units(satsolver)};
  int nf{0};
  int tv{0};

  auto high_touts_first = [&](const Lit l1, const Lit l2) {
    if (summations->isSoutput(l1) && summations->isSoutput(l2)) {
      if (summations->isNegativeSoutput(l1) &&
          summations->isNegativeSoutput(l2))
        return summations->get_olit_index(l1) < summations->get_olit_index(l2);
      else if (summations->isNegativeSoutput(l1))
        return true;
      else if (summations->isNegativeSoutput(l2))
        return false;
      else
        return summations->get_olit_index(l1) > summations->get_olit_index(l2);
    } else if (summations->isSoutput(l1))
      return true;
    else if (summations->isSoutput(l2))
      return false;
    else
      return l1 < l2;
  };
  std::sort(forced.begin(), forced.end(), high_touts_first);

  /*cout << "FORCED:\n";
  for (auto l : forced) {
    if (summations->isSoutput(l))
      cout << '(' << l << ',' << summations->get_olit_idx(l) << ':'
           << summations->get_olit_index(l) << ")\n";
           }*/

  for (auto l : forced) {
    if (summations->isSoutput(l)) { tv++; }
    if (bvars.isBvar(l) || summations->isSoutput(l) || optimizer->lit_in_optimizer(l)) {
      nf++;
      optimizerAddCls({l});
      // cout << "optimizer add clause\n";
    }
  }
  log_if(nf, 1, "c Optimizer: += ", nf, " forced bvars; (", tv,
         " forced summation outputs)\n");
  return nf;
}

int MaxSolver::greedyAddNewForcedBvars() {
  // We pass only forced b-vars to the greedy solver
  int nf{0};
  // bvars.printVars();
  for (auto l : greedyNU.new_units(satsolver)) {
    if (bvars.isBvar(l)) {
      nf++;
      greedysolver->addClause({l});
    }
  }
  if (params.verbosity > 0 && nf > 0)
    cout << "c Add to greedysolver " << nf << " Forced bvars.\n";
  return nf;
}

void MaxSolver::satSolverAddBvarsFromSofts() {
  // If we are using only the Fb theory, when a soft is satisfied by forced
  // literals the corresponding b-variable will not be set. Use this routine
  // to add these forced b-variables to the sat solver. (This allows the sat
  // solver to delete these softs And also to pass the forced b-vars to Optimizer,
  // the muser and the greedy solver perhaps helping them as well.) Note we
  // can only process ordinary variables from the sat solver.
  int nf{};
  for (auto l : satBvarNU.new_units(satsolver))
    if (bvars.isOvar(l)) {
      for (auto sftIdx : sftSatisfied[toInt(l)]) {
        Lit blit = bvars.litOfCls(sftIdx);
        if (satsolver->fixedValue(blit) == l_Undef) {
          ++nf;
          satsolver->addClause({~blit});
          // debug
          // cout << "Adding forced negated blit to satsolver " << ~blit <<
          // "\n";
        }
      }
    }
  if (params.verbosity > 0 && nf > 0)
    cout << "c Add to satsolver " << nf << " forced negated bvars.\n";
}

int MaxSolver::optimizerAddNewClauses() {
  auto n_new_constraints = optimizerClauses.size();
  auto totalLits = static_cast<double>(optimizerClauses.total_size());
  log(1, "c Optimizer: += ", optimizerClauses.size(), " Average size = ",
      fix4_fmt(!optimizerClauses.empty() ? totalLits / static_cast<double>(optimizerClauses.size()) : 0),
      '\n');
  for (size_t i = 0; i < optimizerClauses.size(); i++) {
    optimizerAddCls(optimizerClauses.getVec(i));
  }
  optimizerClauses.clear();
  return static_cast<int>(n_new_constraints);
}

int MaxSolver::greedyAddNewClauses() {
  auto n_new_constraints = greedyClauses.size();

  if (params.verbosity > 1) {
    auto totalLits = static_cast<double>(greedyClauses.total_size());
    cout << "c GREEDY: += " << greedyClauses.size();
    if (!greedyClauses.empty())
      cout << " Clauses. Average size ="
           << fix4_fmt(!greedyClauses.empty() ? totalLits / static_cast<double>(greedyClauses.size())
                                            : 0);
    cout << "\n";
  }
  for (size_t i = 0; i < greedyClauses.size(); i++) {
    greedysolver->addClause(greedyClauses.getVec(i));
  }
  greedyClauses.clear();
  return static_cast<int>(n_new_constraints);
}

void MaxSolver::processMutexes() {
  for (auto& mx : theWcnf->get_SCMxs()) {
    optimizer->add_mutex_constraint(mx);
    greedysolver->addMutexConstraint(mx);
  }
}

vector<vector<Lit>> MaxSolver::find_seeding_clauses(Seed_type seed_type) {
  // find clauses that can be feed into Optimizer.

  vector<vector<Lit>> optimizer_cores;
  vector<vector<Lit>> optimizer_ncores;
  vector<vector<Lit>> optimizer_mixed;
  vector<vector<Lit>> optimizer_ordinary;
  vector<vector<Lit>> seeding_clauses;
  allClausesSeeded = true;
  if (seed_type == Seed_type::none) return seeding_clauses;

  bool is_core, is_ncore, is_mixed;
  for (bool hards : {true, false})
    for (int i = 0; i < static_cast<int>(hards ? theWcnf->nHards() : theWcnf->nSofts());
         i++) {
      vector<Lit> seedingCls;
      seedingCls = hards ? theWcnf->getHard(i) : theWcnf->getSoft(i);
      if (seedingCls.size() < 2) continue;
      if (!hards) seedingCls.push_back(bvars.litOfCls(i));

      is_core = is_ncore = is_mixed = true;
      for (auto l : seedingCls) {
        is_core &= bvars.isCore(l);
        is_ncore &= bvars.isNonCore(l);
        is_mixed &= bvars.isBvar(l);
      }
      bool keep = seed_type >= Seed_type::all ||
          (is_mixed && (seed_type >= Seed_type::mixed)) ||
          (is_ncore && (seed_type >= Seed_type::non_cores)) ||
          (is_core && (seed_type >= Seed_type::cores));

      if (!keep) {
        seedingCls.clear();
        allClausesSeeded = false;
      }

      if (seed_type < Seed_type::all_no_limit && seedingCls.size() == 2 &&
          bvars.areSubsumedByMx(seedingCls[0], seedingCls[1])) {
        seedingCls.clear();
      }

      if (!seedingCls.empty()) {
        if (is_core)
          optimizer_cores.push_back(std::move(seedingCls));
        else if (is_ncore)
          optimizer_ncores.push_back(std::move(seedingCls));
        else if (is_mixed) {
          optimizer_mixed.push_back(std::move(seedingCls));
        } else {
          optimizer_ordinary.push_back(std::move(seedingCls));
        }
      }
    }

  if (params.verbosity > 0) {
    auto n = optimizer_cores.size() + optimizer_ncores.size() + optimizer_mixed.size() +
        optimizer_ordinary.size();
    cout << "c EqSeed: found " << n << " seedable constraints.\n";
    cout << "c EqSeed: " << optimizer_cores.size() << " cores "
         << optimizer_ncores.size() << " non-cores " << optimizer_mixed.size()
         << " mixed-cores " << optimizer_ordinary.size() << " ordinary clauses\n";
  }

  // Now add the accumulated seed constraints up to the supplied limit.
  // prioritize. cores before nonCores before Mixed.
  // Short constraints before long ones.

  auto vecSizeLt = [](const vector<Lit>& v1, const vector<Lit>& v2) {
    return v1.size() < v2.size() || (v1.size() == v2.size() && (&v1 < &v2));
  };

  sort(optimizer_cores.begin(), optimizer_cores.end(), vecSizeLt);
  sort(optimizer_ncores.begin(), optimizer_ncores.end(), vecSizeLt);
  sort(optimizer_mixed.begin(), optimizer_mixed.end(), vecSizeLt);
  sort(optimizer_ordinary.begin(), optimizer_ordinary.end(), vecSizeLt);

  auto addUpTo = [&](vector<vector<Lit>>& c, int& lim, size_t& nAdd) {
    // add up to lim constraints to optimizer. Update lim and number
    // added, return total length of constraints added
    size_t tl{};
    for (nAdd = 0; nAdd < c.size() && static_cast<int>(nAdd) < lim; ++nAdd) {
      tl += c[nAdd].size();
      seeding_clauses.push_back(std::move(c[nAdd]));
    }
    lim -= static_cast<int>(c.size());
    return tl;
  };

  size_t n_cores, n_ncores, n_mixed, n_ordinary;
  size_t l_cores, l_ncores, l_mixed, l_ordinary;
  int limit = (seed_type == Seed_type::all_no_limit)
      ? std::numeric_limits<int>::max()
      : params.seed_max;
  int initial_limit = limit;

  l_cores = addUpTo(optimizer_cores, limit, n_cores);
  l_ncores = addUpTo(optimizer_ncores, limit, n_ncores);
  l_mixed = addUpTo(optimizer_mixed, limit, n_mixed);
  l_ordinary = addUpTo(optimizer_ordinary, limit, n_ordinary);

  if (limit < 0) allClausesSeeded = false;

  if (params.verbosity > 0) {
    cout << "c EqSeed: #seeded constraints " << initial_limit - limit << "\n";
    cout << "c EqSeed: cores            " << n_cores << " Ave length "
         << fix4_fmt(n_cores ? static_cast<float>(l_cores )/ static_cast<float>(n_cores) : 0.0)
         << "\n";
    cout << "c EqSeed: non-cores        " << n_ncores << " Ave length "
         << fix4_fmt(n_ncores ? static_cast<float>(l_ncores )/ static_cast<float>(n_ncores) : 0.0)
         << "\n";
    cout << "c EqSeed: mixed cores      " << n_mixed << " Ave length "
         << fix4_fmt(n_mixed ? static_cast<float>(l_mixed) / static_cast<float>(n_mixed) : 0.0)
         << "\n";
    cout << "c EqSeed: ordinary clauses " << n_ordinary << " Ave length "
         << fix4_fmt(n_ordinary ? static_cast<float>(l_ordinary) / static_cast<float>(n_ordinary)
                                : 0.0)
         << "\n";
    if (allClausesSeeded) cout << "c All clauses can be seeded\n";
  }

  return seeding_clauses;
}

void MaxSolver::printStatsAndExit(int signum, int exitType) {
  if (!printStatsExecuted) {
    printStatsExecuted = true;
    double cpu_time = cpuTime() - globalStartTime + theWcnf->inputTime();
    double mem_used = Minisat::memUsedPeak();

    if (signum >= 0) { cout << "c INTERRUPTED signal " << signum << "\n"; }
    if (!solved) {
      cout << "c unsolved\n";
      cout << "c Best LB Found: " << LB() + theWcnf->baseCost() << "\n";
      cout << "c Best UB Found: " << UB() + theWcnf->baseCost() << "\n";
      uint64_t solnCost;
      int nfalseSofts{};
      // note that since we don't encode an equivalance between the bvars and
      // the corresponding soft clauses, the UB model could have bvars sets to
      // true (cost incurring) even though the underlying soft clause is
      // actually true. If we are checking the solution we use the actual
      // solution cost
      if (params.chkSoln && haveUBModel) {
        solnCost = theWcnf->checkModel(UBmodel, nfalseSofts);
      } else {
        solnCost = UB() + theWcnf->baseCost();
      }
      cout << "o " << solnCost << "\n";
      cout << "s UNKNOWN\n";
      if (haveUBModel) {
        if (params.printBstSoln) {
          cout << "c Best Model Found:\n";
          printSolution(UBmodel);
        }
        cout << "c Number of falsified softs = " << nfalseSofts << "\n";
      } else
        cout << "c No Model of hard clauses found\n";
    }

    cout << "c SAT: #calls " << satsolver->nSolves() << "\n";
    cout << "c SAT: Total time " << time_fmt(satsolver->total_time()) << "\n";
    cout << "c SAT: #muser calls " << muser->nSolves() << " ("
         << fix4_fmt(muser->nSolves()
                         ? muser->nSucc_Solves() * 100.0 / muser->nSolves()
                         : 0)
         << " % successful)\n";
    cout << "c SAT: Minimize time " << time_fmt(muser->total_time()) << " ("
         << time_fmt(satsolver->total_time() > 0.0 ? muser->total_time() * 100.0 /
                             (satsolver->total_time())
                                             : 0)
         << "%)\n";
    cout << "c SAT: Avg constraint minimization "
         << fix4_fmt(muser->nSolves() ? amountConflictMin /
                             static_cast<double>(muser->nSolves())
                                      : 0)
         << "\n";
    cout << "c SAT: number of variables substituted "
         << satsolver->getNSubstituted() << '\n';

    cout << "c GREEDY: #calls " << greedysolver->nSolves() << "\n";
    cout << "c GREEDY: Total time " << time_fmt(greedysolver->total_time())
         << "\n";

    if (optimizer) {
      cout << "c Optimizer: #calls " << optimizer->nSolves() << "\n";
      cout << "c Optimizer: Total time " << time_fmt(optimizer->total_time()) << "\n";
      cout << "c Optimizer: #constraints " << optimizer->nCnstr() << "\n";
      if (optimizer->nCnstr())
        cout << "c Optimizer: Avg constraint size "
             << fix4_fmt(static_cast<double>(optimizer->totalCnstrSize()) /
                         static_cast<double>(optimizer->nCnstr()))
             << "\n";
      cout << "c Optimizer: #non-core constraints " << optimizer->nNonCores() << "\n";
      if (optimizer->nNonCores())
        cout << "c Optimizer: Ave non-core size "
             << fix4_fmt(optimizer->nNonCores() ? static_cast<double>(optimizer->totalNonCore()) /
                                 static_cast<double>(optimizer->nNonCores())
                                            : 0)
             << "\n";

      cout << "c LP-Bounds: Total time " << time_fmt(optimizer->total_lp_time())
           << "\n";
      cout << "c LP-Bounds: #calls " << optimizer->nLPSolves() << "\n";
      if (params.lp_harden) {
        cout << "c LP-Bounds: Forced "
             << n_softs_forced_hard + n_softs_forced_false +
                n_softs_forced_hard_not_in_optimizer + n_ovars_forced_true +
                n_ovars_forced_false + n_touts_forced_true +
                n_touts_forced_false
             << " variables\n";
        if (n_softs_forced_hard > 0)
          cout << "c   hardened softs:              " << n_softs_forced_hard
               << "\n";
        if (n_softs_forced_false > 0)
          cout << "c   falsified softs:            " << n_softs_forced_false
               << "\n";
        if (n_softs_forced_hard_not_in_optimizer > 0)
          cout << "c   hardened softs not in optimizer: "
               << n_softs_forced_hard_not_in_optimizer << "\n";
        if (n_ovars_forced_true > 0)
          cout << "c   ordinary vars made true:    " << n_ovars_forced_true
               << "\n";
        if (n_ovars_forced_false > 0)
          cout << "c   ordinary vars made false:   " << n_ovars_forced_false
               << "\n";
        if (n_touts_forced_true > 0)
          cout << "c   touts made true:            " << n_touts_forced_true
               << "\n";
        if (n_touts_forced_false > 0)
          cout << "c   touts made false:           " << n_touts_forced_false
               << "\n";
      }
    }
    cout << "c MEM MB: " << fix4_fmt(mem_used) << "\n";
    cout << "c CPU: " << time_fmt(cpu_time) << "\n";
  }
  cout << std::flush;
  std::cerr << std::flush;
  fflush(stdout);
  fflush(stderr);
  _exit(exitType);
}

void MaxSolver::reportOptimizer(WeightEstimate optimizerLB, uint64_t solnWt) {
  if (params.verbosity > 0) {
    cout << "c Optimizer returns incumbent with cost " << solnWt
         << " and lower bound of " << optimizerLB
         << " time = " << time_fmt(optimizer->solveTime()) << "\n";
  }
}

void MaxSolver::reportSAT_min(lbool result, double iTime, size_t orig_size,
                              int nMins, double mTime, size_t final_size) {
  if (params.verbosity > 1) {
    cout << "c SAT_MIN: " << result;
    if (result == l_False)
      cout << ", In cnf size = " << orig_size
           << ", reduction = " << orig_size - final_size;
    cout << ", Init Sat time: " << time_fmt(iTime) << ", Min calls: " << nMins
         << ", Min time: " << time_fmt(mTime) << "\n";
  }
}

void MaxSolver::reportForced(const vector<Lit>& forced, uint64_t wt) {
  if (params.verbosity > 0 && !forced.empty()) {
    cout << "c Forced Soft Clauses (#" << forced.size() << ", wt = " << wt
         << "\n";
    if (params.verbosity > 2) outputConflict(forced);
  }
}

lbool MaxSolver::satsolve_min(const Assumps& inAssumps,
                              vector<Lit>& outConflict, double sat_cpu_lim,
                              double mus_cpu_lim) {
  double isatTime{0};
  lbool result = (sat_cpu_lim > 0)
      ? satsolver->solveBudget(inAssumps.vec(), outConflict, sat_cpu_lim)
      : satsolver->solve(inAssumps.vec(), outConflict);
  if (params.verbosity > 2) {
    cout << "c satsolve_min sat result = " << result
         << " conflict = " << outConflict << "\n";
  }
  size_t origsize{outConflict.size()};
  isatTime = satsolver->solveTime();

  muser->startTimer();
  if (result == l_False) {
    if (params.min_type == 1 && outConflict.size() > 2) {
      minimize_muser(outConflict, mus_cpu_lim);
      amountConflictMin += static_cast<int>(origsize - outConflict.size());
      if (params.verbosity > 2) {
        cout << "c satsolve_min after minimizer conflict size = "
             << outConflict.size() << " origsize = " << origsize << "\n";
      }
    }
    if (outConflict.size() == 1 ||
        (origsize > outConflict.size() && outConflict.size() < 8)) {
      // add units found by assumption and short clauses reduced by
      // mus back to the solver
      satsolver->addClause(outConflict);
      if (params.verbosity > 1)
        cout << "c satsolve_min added new clause of size " << outConflict.size()
             << ": from conflict\n";
    }
  }
  if (!params.fbeq) satSolverAddBvarsFromSofts();
  reportSAT_min(result, isatTime, origsize, muser->nSatSolvesSinceTimer(),
                muser->elapTime(), outConflict.size());
  return result;
}

void MaxSolver::minimize_muser(vector<Lit>& con, double mus_cpu_lim) {
  /* Muser tries to remove lits from end of con first.
     Sort so that better lits to remove are later in the vector.
  */

  /*static auto minConf = [this](Lit l1, Lit l2) {
    int sc1 = bLitOccur[bvars.toIndex(l1)]+1;
    int sc2 = bLitOccur[bvars.toIndex(l2)]+1;
    if(bvars.wt(l1) == 0 && bvars.wt(l2) == 0)
    return sc1 < sc2;
    else
    return bvars.wt(l1)/sc1 > bvars.wt(l2)/sc2;
    };*/
  if (!doMin) return;
  size_t reduction{0};
  size_t osize{0};
  if (doMin) {
    osize = con.size();
    // cout << "issue with sort\n";
    // std::sort(con.begin(), con.end(), minConf);
    std::sort(con.begin(), con.end(), blit_lt);
    // cout << "not issue with sort\n";
    if (mus_cpu_lim > 0)
      muser->musBudget(con, mus_cpu_lim);
    else
      muser->mus(con);
    // debug
    // check_mus(con);
    if (!params.fbeq) satSolverAddBvarsFromSofts();
    reduction = osize - con.size();
  }

  if (osize > 1) {
    mtime += muser->solveTime();
    ++mcalls;
    m_sum_reduced_frac +=
        osize ? static_cast<double>(reduction) / static_cast<double>(osize) : 0;
  }

  doMin = params.mus_min_red <= 0
      //|| (mtime < 124.0) //give muser some time to allow rate computation
      // to be more accurate
      || mcalls < 4 || (mtime < 64.0)  // give muser some time to allow rate
                                       // computation to be more accurate
      || (mcalls && (m_sum_reduced_frac / mcalls) > params.mus_min_red);

  if (params.verbosity > 1)
    cout << "c doMin = " << doMin << " mtime = " << mtime
         << " average reduction = "
         << fix4_fmt(mcalls ? m_sum_reduced_frac / mcalls : 0.0) << "\n";
}

void MaxSolver::check_mus(vector<Lit>& con) {
  // Test to see if con is a MUS (DEBUGGING)
  size_t orig_size = con.size();
  vector<Lit> assumps;
  vector<Lit> critical;
  vector<Lit> tmp;
  auto litHash = [](const Lit l) { return std::hash<int>()(toInt(l)); };
  std::unordered_set<Lit, decltype(litHash)> inCon(con.size(), litHash);
  auto findInCon = [&inCon](Lit l) { return inCon.find(l) == inCon.end(); };

  // For sorting the conflict before it is minimized
  //   Can't make all lits in conflict true. Neg bvars:
  //   must make one true == relax one of these
  //   soft clauses. So try to remove low weight neg bvars
  //   so that we must relax a high weight soft.

  //   Pos bvar: must make one false == can't relax
  //   one of these softs. So try to remove high weight pos
  //   bvars, so that we are blocked only from relaxing low
  //   weight softs.

  //   Forcing relaxations is better than blocking.
  //   So try to remove all positives first.

  //   We remove from the end, so sort to put best removals at the end

  // auto mConf = [this](Lit i, Lit j) {
  //   return
  //   (sign(i) && !sign(j))
  //   || (sign(i) && sign(j) && (bvars.wt(var(i)) < bvars.wt(var(j))))
  //   || (!sign(i) && !sign(j) && (bvars.wt(var(i)) > bvars.wt(var(j))));
  //   };

  // std::sort(con.begin(), con.end(), mConf);
  assumps.clear();
  for (auto i : con) assumps.push_back(~i);

  if (satsolver->solve(assumps, tmp) == l_True)
    cout << "check_mus: ERROR mus not unsatisfiable\n";

  while (!con.empty()) {
    Lit min = con.back();
    con.pop_back();

    assumps.clear();
    for (auto i : critical)
      assumps.push_back(~i);
    for (auto i : con) assumps.push_back(~i);

    if (satsolver->solve(assumps, tmp) == l_True) {
      // min was critical
      critical.push_back(min);
    } else {
      inCon.clear();
      for (auto lt : tmp) inCon.insert(lt);
      auto p = std::remove_if(con.begin(), con.end(), findInCon);
      con.erase(p, con.end());
    }
  }
  con = critical;

  if (con.size() != orig_size) {
    cout << "check_mus: ERROR mus not minimal orig size = " << orig_size
         << " reduced size = " << con.size() << "\n";
    cout << " conflict = " << con << "\n";
  }
}

void MaxSolver::outputConflict(const vector<Lit>& con) {
  cout << "conflict clause (" << con.size() << "): ";
  for (auto i : con)
    cout << i << ':' << satsolver->fixedValue(i) << ' ';
  cout << "\n";
}

// Currently not used. But if we call satsolver->pruneLearnts
// This function will be used to determine which learnts to delete
// Potentially inefficient if called frequently...requires copying
// Sat solver's clause into passed std:vector.
bool MaxSolver::deleteLearntTest(const vector<Lit>& c) const {
  if (c.size() <= 3) return false;
  // keep hard learnts
  // if (!params.delete_hard_learnts) {
  bool containsBVar = false;
  for (const auto i : c) {
    if (bvars.isBvar(i)) {
      containsBVar = true;
      break;
    }
  }
  // no b-var==> hard learnt
  if (!containsBVar) { return false; }
  return true;
}

void MaxSolver::unsatFound() {
  cout << "c Hard Clauses are UNSAT.\n";
  cout << "s UNSATISFIABLE\n";
  updateLB(WeightEstimate(theWcnf->totalWt() + 1));
  unsat = true;
  solved = true;
  cout << "c Final LB: " << LB() << "\n";
  cout << "c Final UB: " << UB() << "\n";
  cout << std::flush;
}

void MaxSolver::optFound(const std::string& reason) {
  cout << reason << "\n";
  // the following works only because all of the transformations
  // preformed by WCNF are cost preserving. Otherwise we should
  // convert the UBmodel to the input file model and take its cost.
  uint64_t solCost = UB() + theWcnf->baseCost();
  // cout << "UB(): " << UB() << "\n";
  // cout << "theWcnf->baseCost(): " << theWcnf->baseCost() << "\n";

  if (params.chkSoln) {
    int nfalseSofts;
    uint64_t model_cost = theWcnf->checkModel(UBmodel, nfalseSofts);
    if (theWcnf->isUsingMaxPre()) {
      //Weight pp_model_cost = theWcnf->checkPreprocessingModel(UBmodel, nfalseSofts) + theWcnf->baseCost();
      uint64_t pp_model_cost = theWcnf->checkPreprocessingModel(UBmodel, nfalseSofts);

      if (static_cast<long double>(max(pp_model_cost, solCost) - min(pp_model_cost, solCost)) > absGap) {
        cout << "c ERROR incorrect model cost reported\n"
            << "c model cost = " << pp_model_cost
            << " computed cost = " << solCost << "(UB = " << UB()
            << " basecost = " << theWcnf->baseCost()
            << ") difference = " << max(pp_model_cost, solCost) - min(pp_model_cost, solCost) << std::endl;
      } else {
        cout << "c Solved: Number of falsified softs = " << nfalseSofts << "\n";
      }
      cout << "o " << model_cost << "\n";
      cout << "s OPTIMUM FOUND\n";
    } else {
      if (static_cast<long double>(max(model_cost, solCost) - min(model_cost, solCost)) > absGap) {
        cout << "c ERROR incorrect model cost reported\n"
             << "c model cost = " << model_cost
             << " computed cost = " << solCost << "(UB = " << UB()
             << " basecost = " << theWcnf->baseCost()
             << ") difference = " << max(model_cost, solCost) - min(model_cost, solCost)  << std::endl;
      } else {
        cout << "c Solved: Number of falsified softs = " << nfalseSofts << "\n";
      }
    }

  }
  if(!(theWcnf->isUsingMaxPre())){
    cout << "o " << solCost << "\n";
    cout << "s OPTIMUM FOUND\n";
  }

  solved = true;
  if (params.printSoln) printSolution(UBmodel);

  cout << std::flush;
}

void MaxSolver::checkModel(const std::string& location) {
  if (params.chkSoln) {
    cout << "c CHECKING model found at " << location << "\n";
    int nfalseSofts;
    auto soln_cost{theWcnf->checkModel(UBmodel, nfalseSofts)};
    cout << "c Model reported has cost " << soln_cost << " falsifying "
         << nfalseSofts << " softs.\n";
    cout << "c UB cost = " << UB()
         << " base cost = " << theWcnf->baseCost()
         << " totalclswt = " << theWcnf->totalClsWt() << '\n';
    cout << " Diff = " <<  (UB() + theWcnf->baseCost() >= soln_cost ? UB() + theWcnf->baseCost() - soln_cost : -1 * static_cast<int64_t>(soln_cost - UB() - theWcnf->baseCost()))
         << '\n';
  }
}

void MaxSolver::printCurClause(const vector<Lit>& cls) {
  cout << '[';
  for (auto i = cls.begin(); i != cls.end() - 1; ++i)
    cout << *i << ':' << satsolver->fixedValue(*i) << ", ";
  if (!cls.empty())
    cout << cls.back() << ':' << satsolver->fixedValue(cls.back());
  cout << ']';
}

void MaxSolver::printNclausesInSatSolver(const std::string& msg) {
  log(1, "c ", msg, " sat solver has ",
      satsolver->getNRedundant() + satsolver->getNIrredundant(),
      " clauses: ", satsolver->getNRedundant(), " redundant, ",
      satsolver->getNIrredundant(), " irredundant.\n");
}

void MaxSolver::printErrorAndExit(const char* msg) {
  cout << msg << "\n";
  printStatsAndExit(-1, 1);
}

void MaxSolver::printSolution(const vector<lbool>& model) {
  // For the Evaluation. Prints the "v " line, which contains the last
  // satisfying assignment found by the SAT solver (only original
  // literals, no b-vars).
  // Typically model is filled in before calling, but if model is
  // incomplete (contains l_Undef) these vars will be printed as false
  // in the code below.
  vector<lbool> external_model = theWcnf->rewriteModelToInput(model);
  if (!params.printOldFormat) {
    std::string vline(external_model.size() + 2, ' ');
    vline[0] = 'v', vline[1] = ' ';
    for (size_t i = 0; i < external_model.size(); i++)
      vline[i + 2] = (external_model[i] == l_True ? '1' : '0');
    cout << vline << std::endl;
    // cout << "v ";
    // for (size_t i = 0; i < external_model.size(); i++) {
    //   cout << (external_model[i] == l_True ? '1' : '0');
    // }
    // cout << std::endl;
  } else {
    cout << 'v';
    for (size_t i = 0; i < external_model.size(); i++) {
      cout << ' ' << (external_model[i] == l_True ? "" : "-") << i + 1;
    }
    cout << std::endl;
  }
}

void MaxSolver::configBvar(Var bvar, SatSolver* slv) {
  // Configure any blits after they have been added to the sat solver
  // Should be passed literal appearing in soft clause (i.e.,
  // blit=false ==> enforce clause)
  // In particular we must stop the solver from eliminating
  // any b-variable.
  // slv->freezeVar(bvar);

  // set default polarity so as to make the b-var harden the clause
  //
  slv->setPolarity(
      (bvars.coreIsPos(bvar) || bvars.orig_coreIsPos(bvar)) ? l_False : l_True,
      bvar);
}

void MaxSolver::addHards(SatSolver* slv) {
  for (int i = 0; i < static_cast<int>(theWcnf->nHards()); i++) {
    for (auto lt : theWcnf->hards()[i])
      if (bvars.isBvar(lt) || (params.mx_seed_originals && bvars.inMutex(lt)))
        configBvar(var(lt), slv);
    slv->addClause(theWcnf->getHard(i));
  }
}

void MaxSolver::addSofts(SatSolver* slv) {
  for (int i = 0; i < static_cast<int>(theWcnf->nSofts()); i++) {
    Lit blit = bvars.litOfCls(i);
    /*cout << "Soft clause " << i << ' ' << theWcnf->getSoft(i) << "\n"
      << "blit = " << blit << "\n";*/
    if (theWcnf->softSize(i) > 1) {
      // Only non-unit softs get added to solver (units are handled in the
      // assumptions)
      vector<Lit> sftCls{theWcnf->getSoft(i)};
      sftCls.push_back(blit);
      // printCurClause(sftCls);
      // cout << "\n";
      for (const auto lt : sftCls)
        if (bvars.isBvar(lt) || (params.mx_seed_originals && bvars.inMutex(lt)))
          configBvar(var(lt), slv);
      slv->addClause(sftCls);
    }
  }
}

void MaxSolver::addSoftEqs(SatSolver* slv, bool removable) {
  // add eqs to solver. Optionally make them removable
  // Note all softs processed here should have already been added
  // to the solver to config their b-vars.
  vector<Lit> eqcls(removable ? 3 : 2, lit_Undef);
  if (removable && eqCvarPos == lit_Undef) {
    eqCvar = bvars.newCtrlVar();
    eqCvarPos = mkLit(eqCvar);
  }
  int n_eqs{};
  for (int i = 0; i < static_cast<int>(theWcnf->nSofts()); i++) {
    if (theWcnf->softSize(i) <= 1) continue;
    Lit bneg = ~bvars.litOfCls(i);
    for (auto l : theWcnf->softs()[i]) {
      eqcls[0] = ~l;
      eqcls[1] = bneg;
      if (removable) eqcls[2] = eqCvarPos;
      // note addClause modifies eqcls
      slv->addClause(eqcls);
      ++n_eqs;
    }
  }
  log(1, "c Added ", n_eqs, " extra binary clauses for Fbeq theory\n");
}

void MaxSolver::initSftSatisfied() {
  vector<vector<int>> satByLit(theWcnf->nVars() * 2, vector<int>{});
  for (int i = 0; i < static_cast<int>(theWcnf->nSofts()); i++)
    for (auto lt : theWcnf->softs()[i]) satByLit[toInt(lt)].push_back(i);
  for (auto& v : satByLit) sftSatisfied.addVec(v);
  // Debug
  /*cout << "Softs\n";
    cout << theWcnf->softs();
    cout << "\nFinal occurance list\n";
    cout << sftSatisfied;*/
}

uint64_t MaxSolver::updateUB_from_true_lits(vector<Lit>& trueLits) {
  haveUBModel = true;
  UBmodel.clear();
  UBmodel.resize(bvars.n_vars(), l_Undef);
  for (auto l : trueLits) { UBmodel[var(l)] = sign(l) ? l_False : l_True; }

  UBmodelSofts.clear();
  UBmodelSofts.resize(theWcnf->nSofts(), l_Undef);
  uint64_t w{};
  for (int i = 0; i < static_cast<int>(theWcnf->nSofts()); i++) {
    bool is_sat{false};
    for (auto l : theWcnf->softs()[i]) {
      auto makes_true = sign(l) ? l_False : l_True;
      if (UBmodel[var(l)] == makes_true) {
        is_sat = true;
        break;
      }
    }
    if (!is_sat)
      UBmodelSofts[i] = l_False;
    else {
      UBmodelSofts[i] = l_True;
      w += theWcnf->getWt(i);
    }
  }
  sat_wt = w;
  assert(theWcnf->totalClsWt() >= w);
  return theWcnf->totalClsWt() - w;
}

uint64_t MaxSolver::updateUB() {
  // return weight of new model...update UB if it is a better model.
  uint64_t w = getSatClsWt();
  if (!haveUBModel || w > sat_wt) {
    sat_wt = w;
    if (params.verbosity > 0) {
      cout << "c New UB found " << UB() << "\n";
      cout << "c Elapsed time " << time_fmt(cpuTime() - globalStartTime)
           << "\n";
    }
    have_new_UB_model = true;
    setUBModel();
    // checkModel("");
  }
  assert(theWcnf->totalClsWt() >= w);
  return theWcnf->totalClsWt() - w;
}
void MaxSolver::setUBModel() {
  // copy sat solvers model to UBmodel; Note sat solver's model might
  // be incomplete resulting in l_Undef as the value of some variables
  haveUBModel = true;
  if (bvars.n_vars() > UBmodel.size()) UBmodel.resize(bvars.n_vars(), l_Undef);
  for (int i = 0; i < static_cast<int>(bvars.n_vars()); i++)
    UBmodel[i] = satsolver->modelValue(i);
  for (int i = 0; i < static_cast<int>(theWcnf->nSofts()); i++) {
    UBmodelSofts[i] = tmpModelSofts[i];
    if (UBmodelSofts[i] == l_True) {
      // check if blit is set to true (it shouldn't be)
      auto blit = bvars.litOfCls(i);
      if (UBmodel[var(blit)] == (sign(blit) ? l_False : l_True) &&
          blit_true_warning) {
        cout << "c WARNING blit in model not set to false when soft is "
                "satisfied\n";
        blit_true_warning = false;
      } else if (UBmodel[var(blit)] == l_Undef) {
        cout << "c setting unset blit in UBmodel\n";
        UBmodel[var(blit)] = sign(blit) ? l_True : l_False;
      }
    }
  }
}

uint64_t MaxSolver::getSatClsWt() {
  // return sum of weight of satisfied clauses.
  // Note sat solver's model might be incomplete.
  // and bvars might not be set.
  uint64_t w{0};
  for (int i = 0; i < static_cast<int>(theWcnf->nSofts()); i++) {
    bool is_sat = false;
    // calling theWcnf->softs() avoids copying soft clauses.
    for (auto ell : theWcnf->softs()[i])
      if (satsolver->modelValue(ell) == l_True) {
        is_sat = true;
        break;
      }
    if (is_sat) {
      w += theWcnf->getWt(i);
      tmpModelSofts[i] = l_True;
    } else {
      tmpModelSofts[i] = l_False;
    }
    /*else {
      cout << i << "-th soft falsified bvar = "
      << bvars.litOfCls(i) << " value = "
      << satsolver->modelValue(bvars.litOfCls(i)) << "\n";
      cout << "[ ";
      for(auto ell : theWcnf->softs()[i]) {
      cout << ell << satsolver->modelValue(ell) << ' ';
      }
      cout << "]\n";
      }*/
  }
  return w;
}

uint64_t MaxSolver::getForcedWt() {
  // return weight of forced b-vars. Note that
  // this works with both fb and fbeq. In fb the solver could set some
  // b-vars arbitrarily. But it can't force them to be true.
  uint64_t forced_wt_local{0};
  for (auto blit : bvars.getCoreLits()) {
    auto val = satsolver->fixedValue(blit);
    if (val == l_True) forced_wt_local += bvars.wt(blit);
  }
  return forced_wt_local;
}

uint64_t MaxSolver::getWtOfBvars(const vector<Lit>& blits) {
  uint64_t w{0};
  // cout << "true b lits: ";
  for (auto b : blits) {
    if (bvars.isBvar(b)) {
      w += bvars.wt(b);
      /*if (bvars.wt(b) > 0)
        cout << b << ' ';*/
    }
  }
  // cout << "\n";
  return w;
}

void MaxSolver::store_optimizer_greedy_cls(const vector<Lit>& cls) {
  // clauses of size 1 are forced in sat solver and will
  // be added by AddNewForcedBvars; Only cores are added to the greedy
  // solver
  if (cls.size() <= 1) return;
  optimizerClauses.addVec(cls);
  bool core{true}, core_summation{true};
  for (auto lt : cls) {
    core &= bvars.isCore(lt);
    core_summation &= (bvars.isCore(lt) || summations->isSoutput(lt));
  }
  if (core) {
    incrBLitOccurrences(cls);
    greedyClauses.addVec(cls);
  }
  if (params.abstract && core_summation) summations->add_core(cls);
}

vector<Lit> MaxSolver::greedySoln(bool need_soln) {
  // Compute a new greedy solution. Must use the greedy solver
  // if useGreedy, and must return a solution if need_soln.
  // Otherwise if we are using the greedy solver and no
  // new conficts have been added to it we do not return a solution
  //(return an empty vector)

  vector<Lit> soln;
  int nc{0};
  nc += greedyAddNewForcedBvars();
  nc += greedyAddNewClauses();
  if (need_soln || nc) {
    soln = greedysolver->solve();
    if (params.verbosity > 1) {
      cout << "c Greedy: soln cost = " << getWtOfBvars(soln) << "\n";
    }
  } else if (params.verbosity > 0) {
    cout << "c no new constraints for greedy skipping call to solver\n";
  }
  return soln;
}

bool MaxSolver::vec_isCore(const vector<Lit>& core) {
  for (auto l : core)
    if (bvars.isNonCore(l)) return (false);
  return true;
}

bool MaxSolver::BLitOrderLt::operator()(const Lit l1, const Lit l2) const {
  // must be strict weak order:
  // if either L1 or L2 is a Tvar order it infront
  bool retval{false};
  if (!bvars.isBvar(l1) && !bvars.isBvar(l2))
    retval = (l1 < l2) ^ gt;
  else if (!bvars.isBvar(l1))
    retval = 1 ^ gt;
  else if (!bvars.isBvar(l2))
    retval = 0 ^ gt;
  else {
    int oc1 = (*occurCount)[bvars.toIndex(l1)];
    int oc2 = (*occurCount)[bvars.toIndex(l2)];
    uint64_t wt1 = bvars.wt(l1);
    uint64_t wt2 = bvars.wt(l2);
    // bool retval {0};

    if (wt1 == 0 && oc1 > 0) {  // l1 is super---satisfies cores at zero cost
      if (wt2 == 0 && oc2 > 0)  // so is l2
        if (oc1 == oc2)
          retval = (l1 < l2);  // order lits the same for gt and lt
        // when discriminators are equal
        else
          retval = (oc1 < oc2) ^ gt;  // XOR: we know that oc1 !=
      // oc2. So if (oc1 < oc2) == 0,
      // then l1 > l2.
      else                           // l2 is not super
        retval = gt;                 // l1 > l2
    } else if (wt2 == 0 && oc2 > 0)  // l1 is not super but l2 is
      retval = !gt;                  // l1 < l2
    else {
      // Neither is super compute merit
      long double m1{0.0};
      long double m2{0.0};

      // note since lits not super wt == 0 ==> oc == 0; no division by 0
      m1 = (oc1 == 0) ? -static_cast<long double>(wt1) : static_cast<long double>(oc1) / wt1;
      m2 = (oc2 == 0) ? -static_cast<long double>(wt2) : static_cast<long double>(oc2) / wt2;

      if (m1 == m2) {
        if (bvars.clsSize(l1) == bvars.clsSize(l2))
          retval = (l1 < l2);
        else
          retval = (bvars.clsSize(l1) < bvars.clsSize(l2)) ^ gt;
      } else
        retval = (m1 < m2) ^ gt;
    }
  }
  return retval;
}
