/***********[bvars.h]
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
#ifndef BVARS_h
#define BVARS_h

#include <algorithm>
#include <vector>
#include "../core/wcnf.h"

#ifdef GLUCOSE
namespace Minisat = Glucose;
#endif

using Minisat::Lit;
using Minisat::mkLit;
using Minisat::sign;
using Minisat::var;

// We no longer add new b-vars to unit clauses...this means that units
// are modeled more like in fbeq than fb. That is, for a unit soft (l)
// the b-lit is -l. (B-lit false means soft clause must be
// satisfied). In Fb, the b-lit true does not force the clause to be
// falsified...but for units it does even when Fb is used.

struct Var_type {
  uint8_t original : 1;
  uint8_t bvar : 1;
  uint8_t core_is_pos : 1;
  uint8_t in_mutex : 1;
  uint8_t orig_core_is_pos : 1;
  uint8_t dvar : 1;
  uint8_t summation : 1;
  uint8_t cntrl : 1;
  Var_type()
      : original{false},
        bvar{false},
        core_is_pos{false},
        in_mutex{false},
        orig_core_is_pos{false},
        dvar{false},
        summation{false},
        cntrl{false} {}
};

std::ostream& operator<<(std::ostream& os, const Var_type& x);

class Bvars {
  // Helper class to manage mapping of b-variables to soft clauses.
 public:
  Bvars(const Wcnf* f);
  ~Bvars() = default;

  // number and sizes
  [[nodiscard]] size_t n_bvars() const { return nBvars; }
  [[nodiscard]] size_t n_blits() const { return nBvars * 2; }
  [[nodiscard]] size_t n_ovars() const { return nOvars; }
  [[nodiscard]] size_t n_vars() const { return var_types.size(); }

  // make new variables
  Var newBVar() {
    auto v = make_newVar();
    var_types[v].bvar = true;
    return v;
  }
  Var newCtrlVar() {
    auto v = make_newVar();
    var_types[v].cntrl = true;
    return v;
  }
  Var newSummationVar() {
    auto v = make_newVar();
    var_types[v].summation = true;
    return v;
  }

  // blit of soft clause
  [[nodiscard]] Var varOfCls(const int i) const { return var(litOfCls(i)); }
  // making litOfCls(i) true relaxes soft clause i---incurring a cost
  // in fbeq it means that the clause is falsified
  [[nodiscard]] Lit litOfCls(int i) const {
    assert(static_cast<size_t>(i) < theWcnf->nSofts());
    return clsBlit[i];
  }

  // Soft clause index of a bvar/blit
  [[nodiscard]] int clsIndex(const Var v) const {
    assert(isBvar(v));
    return bvarCls[v];
  }
  [[nodiscard]] int clsIndex(Lit l) const { return clsIndex(var(l)); }

  // convert a b-variable to its core lit or non-core lit (core lit = True ==>
  // relax corresponding soft clause)
  [[nodiscard]] Lit coreLit(Var v) const { return litOfCls(clsIndex(v)); }
  [[nodiscard]] Lit nonCoreLit(Var v) const { return ~coreLit(v); }

  // Variable is a bvar
  [[nodiscard]] bool isBvar(Var v) const { return var_types[v].bvar; }
  [[nodiscard]] bool isBvar(Lit l) const { return isBvar(var(l)); }

  // return true if bvar appears positively/negatively in soft clause.
  // I.e., setting to true/false incurs cost of sone soft clause.
  [[nodiscard]] bool coreIsPos(Var v) const { return isBvar(v) && var_types[v].core_is_pos; }
  [[nodiscard]] bool coreIsPos(Lit l) const { return coreIsPos(var(l)); }
  [[nodiscard]] bool coreIsNeg(Var v) const { return isBvar(v) && !coreIsPos(v); }
  [[nodiscard]] bool coreIsNeg(Lit l) const { return coreIsNeg(var(l)); }

  // Lit is a core bvar if it relaxes a clause when made true (falsifies clause
  // in Fbeq) it can appear in a core constraint non core bvars can appear in a
  // non-core constraint
  [[nodiscard]] bool isCore(Lit l) const { return isBvar(l) && (sign(l) != coreIsPos(l)); }
  // bool isCore(Lit l) const { return isBvar(l) && l == litOfCls(clsIndex(l));
  // }
  [[nodiscard]] bool isNonCore(Lit l) const { return isCore(~l); }

  // is original variable (could also be a bvar!)
  [[nodiscard]] bool isOvar(Var v) const { return var_types[v].original; }
  [[nodiscard]] bool isOvar(Lit l) const { return isOvar(var(l)); }

  // appears in mutex
  [[nodiscard]] bool inMutex(Var v) const { return var_types[v].in_mutex; }
  [[nodiscard]] bool inMutex(Lit l) const { return inMutex(var(l)); }

  // var appears in a mutex and making it postive/negative incurred the cost of
  // that original soft clause (i.e., before these softs were encoded into a
  // mutex)
  [[nodiscard]] bool orig_coreIsPos(Var v) const {
    return inMutex(v) && var_types[v].orig_core_is_pos;
  }
  [[nodiscard]] bool orig_coreIsPos(Lit l) const { return orig_coreIsPos(var(l)); }
  [[nodiscard]] bool orig_coreIsNeg(Var v) const { return inMutex(v) && !orig_coreIsPos(v); }
  [[nodiscard]] bool orig_coreIsNeg(Lit l) const { return orig_coreIsNeg(var(l)); }

  // This literal was originally a core or non-core bvar (before mx processing)
  [[nodiscard]] bool orig_IsCore(Lit l) const {
    return inMutex(l) && (sign(l) != orig_coreIsPos(l));
  }
  [[nodiscard]] bool orig_IsNonCore(Lit l) const { return orig_IsCore(~l); }

  [[nodiscard]] int getMxNum(Var v) const { return mxNum[v]; }
  [[nodiscard]] int getMxNum(Lit l) const { return getMxNum(var(l)); }

  [[nodiscard]] Lit getMxDLit(Var v) const {
    assert(inMutex(v));
    return theWcnf->get_SCMxs()[getMxNum(v)].encoding_lit();
  }
  [[nodiscard]] Lit getMxDLit(Lit l) const { return getMxDLit(var(l)); }

  [[nodiscard]] bool inCoreMx(Var v) const {
    return inMutex(v) && theWcnf->get_SCMxs()[getMxNum(v)].is_core();
  }
  [[nodiscard]] bool inCoreMx(Lit l) const { return inCoreMx(var(l)); }
  [[nodiscard]] bool inNonCoreMx(Var v) const {
    return inMutex(v) && !theWcnf->get_SCMxs()[getMxNum(v)].is_core();
  }
  [[nodiscard]] bool inNonCoreMx(Lit l) const { return inNonCoreMx(var(l)); }

  [[nodiscard]] bool isDvar(Var v) const { return var_types[v].dvar; }
  [[nodiscard]] bool isDvar(Lit l) const { return isDvar(var(l)); }

  [[nodiscard]] bool isCntrl(Var v) const { return var_types[v].cntrl; }
  [[nodiscard]] bool isCntrl(Lit l) const { return var_types[var(l)].cntrl; }

  // Map bvar or blit to a 0 based index---allowing
  // storing vector based data about bvars/blits
  [[nodiscard]] int toIndex(Var v) const {
    assert(isBvar(v));
    return clsIndex(v);
  }
  [[nodiscard]] int toIndex(Lit l) const {
    assert(isBvar(l));
    return clsIndex(l) * 2 + (int)sign(l);
  }

  [[nodiscard]] bool areSubsumedByMx(Lit l1, Lit l2) const {
    // binary clause (l1, l2) is subsumed by mutex information.
    return (inMutex(l1) && inMutex(l2) && getMxNum(l1) == getMxNum(l2) &&
            ((orig_IsNonCore(l1) && orig_IsNonCore(l2) && inCoreMx(l1)) ||
             (orig_IsCore(l1) && orig_IsCore(l2) && inNonCoreMx(l1))));
  }

  // Weight of a bvar, blit. For blit this is the cost of making the
  // literal true (zero if the lit hardens rather than relaxes the
  // clause.
  [[nodiscard]] uint64_t wt(Var v) const {
    assert(isBvar(v));
    return theWcnf->getWt(clsIndex(v));
  }
  [[nodiscard]] uint64_t wtNcls(int i) const {
    assert((size_t)i < n_bvars());
    return theWcnf->getWt(i);
  }

  [[nodiscard]] uint64_t wt(Lit l) const {
    assert(isBvar(l));
      // bool isCore(Lit l) const { return isBvar(l) && (sign(l) != coreIsPos(l)); }
    // cout << "l = " << l << " isBVar() = " << isBvar(l) << " sign = "
        //  << sign(l) << " coreIsPos = " << coreIsPos(l) << "\n";
    return isCore(l) ? theWcnf->getWt(clsIndex(l)) : 0;
  }
  // Edgar changes start.
  // If we are sure that the literal is a core literal, we can use this function
  [[nodiscard]] uint64_t wt_core(const Lit l) const {
    assert(isBvar(l));
    return theWcnf->getWt(clsIndex(l));
  }
  // Edgar changes end.
  [[nodiscard]] size_t clsSize(Var v) const {
    assert(isBvar(v));
    return theWcnf->softSize(clsIndex(v));
  }
  [[nodiscard]] size_t clsSize(Lit l) const {
    assert(isBvar(l));
    return clsSize(var(l));
  }

  [[nodiscard]] uint64_t maxWt() const { return theWcnf->maxSftWt(); }
  [[nodiscard]] uint64_t minWt() const { return theWcnf->minSftWt(); }

  // Return a vector containing all the bvars.
  [[nodiscard]] vector<Var> getvars() const {
    vector<Var> vars(n_bvars());
    for (int i = 0; i < static_cast<int>(n_bvars()); i++) vars[i] = varOfCls(i);
    return vars;
  }

  // Return a vector containing all core lits---make these true and the soft
  // clauses are falsified
  [[nodiscard]] vector<Lit> getCoreLits() const {
    vector<Lit> lits(n_bvars());
    for (int i = 0; i < static_cast<int>(n_bvars()); i++) lits[i] = litOfCls(i);
    return lits;
  }

  void printVars();
  void print_var_types();

 private:
  Var make_newVar() {
    var_types.emplace_back();
    return static_cast<int>(var_types.size()) - 1;
  }
  const Wcnf* theWcnf;
  size_t nBvars{}, nOvars{};

  vector<Lit> clsBlit;  // map from clause index to blit of clause
  // map from b-var to clause index (sign determined by clsBlit)
  vector<int> bvarCls;
  vector<Var_type> var_types;
  vector<int> mxNum;  // map from variables to mutex they are in
};

#endif
