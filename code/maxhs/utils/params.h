/***********[params.h]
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
#ifndef PARAMS_h
#define PARAMS_h
#include <string>
#include "../core/maxsolvertypes.h"

class Params {
  // MaxSolver helper class to manage its settable parameters.
 public:
  void readOptions();
  int verbosity;
  int mverbosity;
  int sverbosity;
  const double noLimit{-1.0};
  int min_type;
  double mus_cpu_lim;
  double mus_min_red;
  double dsjnt_cpu_per_core;
  double dsjnt_cpu_for_hs;
  double dsjnt_mus_cpu_lim;
  double optcores_cpu_per;
  bool dsjnt_phase;
  bool use_hs_slv;
  double hs_cpu;
  bool use_lsu_slv;
  double lsu_unwt_cpu;
  double lsu_wt_cpu;
  int lsu_max_vars;

  bool fbeq;
  bool printOptions;
  bool printBstSoln;
  bool printSoln;
  bool printOldFormat;
  bool flush_io;
  bool chkSoln;
  double tolerance;

  CoreType coreType;
  CoreRelaxFn coreRelaxFn;

  int seed_type;
  int seed_max;
  bool seed_learnts;
  int seed_all_limit;
  double seed_all_cpu;
  double frac_to_relax;
  int frac_rampup_start;
  int frac_rampup_end;
  int max_cores_before_optimizer;
  int max_cpu_before_optimizer;
  double all_seeded_first_optimizer_cpu;
  double all_seeded_first_abs_cpu;
  double all_seeded_2nd_abs_cpu;
//  int max_optimizer_calls_before_opt;
  bool lp_harden;
    bool lp_harden_reduced;

  int sort_assumps;
  bool bestmodel_mipstart;
  bool nonopt_rand;
  bool nonopt_maxoccur;
  bool nonopt_frac;
  bool find_forced;

  double optimizer_min_ticks;
  int optimizer_threads;
  bool optimizer_tune;
  bool optimizer_data_chk;
  bool optimizer_write_model;
  bool optimizer_output;

  int optimizer_pop_nsoln;
  double optimizer_pop_cpu_lim;
  // int optimizer_solnpool_cap;

  // double trypop_optimizertime_ub;
  // double trypop_feedtime_lb;
  int trypop;
  int conflicts_from_ub;
  bool wcnf_eqs;
  bool wcnf_harden;
  bool wcnf_units;

  bool simplify_and_exit;
  int mx_find_mxes;
  int mx_mem_limit;
  bool mx_seed_originals;
  bool use_maxpre;
  double maxpre_time;

  bool abstract;
  double abstract_max_ave_size;
  int abstract_optimizer_cores;
  int abstract_greedy_cores;
  int abstract_min_size;
  int abstract_max_core_size;
  int abstract_min_cores;
  int abstract_assumps;
  double cpu_per_exhaust;
  double abstract_gap;
  double initial_abstract_gap;
  double abs_cpu;

  bool mx_constrain_hs;
  double mx_cpu_lim;
  std::string instance_file_name;
  std::string optimizer;
  std::string maxpre_technique;
};

extern Params params;

#endif
