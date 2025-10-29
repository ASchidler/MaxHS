
#ifndef OPTIMIZER_H
#define OPTIMIZER_H


#include <vector>

#include "maxhs/core/bvars.h"
#include "maxhs/core/maxsolvertypes.h"
#include "maxhs/core/summanager.h"



namespace MaxHS_Iface {

struct CBInfo {
// we only add constraints to the model. So optimal solution to
// previous solve is LB on this solve. Hence if we find an incumbent
// with obj-value equal to LB we can terminate: that incumbent is optimal
//(pointed out by George Katsirelos).
Optimizer* optimizerObject;
double LB;
double UB;
double absGap;
double optimizer_start_ticks;
bool found_opt;
bool found_better_soln;
};

enum class Optimizer_solver_type { with_lp, no_lp };
enum class Optimizer_callback_type {
  no_callback,
  stop_less_than_ub,
  stop_less_than_equal_ub
};
enum class Optimizer_soln_status { error, no_solution, feasible, optimal };


class Optimizer {
public:
  virtual ~Optimizer() = default;

  virtual std::pair<Weight, Optimizer_soln_status> solveBudget(
      vector<Lit>& solution, double UB, double timeLimit,
      Optimizer_callback_type callback_type =
          Optimizer_callback_type::stop_less_than_ub) = 0;

  virtual std::pair<Weight, Optimizer_soln_status> solve(
    vector<Lit>& solution, double UB,
    Optimizer_callback_type callback_type =
        Optimizer_callback_type::stop_less_than_ub) = 0;

  virtual int populate(double timeLimit, double gap) = 0;
  virtual int populate(double gap) = 0;
  virtual void getPopulatedSolution(int, vector<Lit>&) = 0;

  virtual Weight solve_lp_relaxation(vector<double>& solution,
                             vector<double>& reduced_costs,
                             vector<Var>& cplex_vars) = 0;

  virtual bool is_valid() = 0;
  virtual bool filter_by_units(vector<Lit>& theCon) = 0;
  virtual void add_clausal_constraint(vector<Lit>& con) = 0;
  virtual void add_processed_clause(const vector<Lit>& theCon) = 0;

  virtual bool add_mutex_constraint(const SC_mx& mx) = 0;
  virtual bool add_sum_constraint(vector<Lit>&, int64_t) = 0;
  virtual bool var_in_optimizer(Var v) = 0;
  virtual bool lit_in_optimizer(Lit l) = 0;


  // stats
  virtual int nCnstr() = 0;
  virtual uint64_t totalCnstrSize() = 0;
  virtual int nNonCores() = 0;
  virtual uint64_t totalNonCore() = 0;

  virtual double solveTime() = 0;
  virtual double total_time() = 0;

  virtual double total_lp_time() = 0;
  virtual int nSolves() = 0;
  virtual int nLPSolves() = 0;

  virtual void processError(int status, bool terminal, const char* msg) = 0;

};
Optimizer* optimizer_create(Bvars& b, SumManager* s, vector<lbool>& ubmodelsofts,
             vector<lbool>& ubmodel, bool integerWts,
             Optimizer_solver_type solver_type = Optimizer_solver_type::with_lp);

}

#endif // OPTIMIZER_H