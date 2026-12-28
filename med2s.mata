*------------------------------------------------------------------------------
* med2s.mata  --  med2s package 1.1.0 (2026-12-28)
*
* 1.1.0 (2026-12-28, version string "1.1.0-3", branch multimed)  Several mediators:
*      _med2s_mmom() (within-unit moment matrices), _med2s_mquad() (clustered
*      SE of u'(S1 - S0)u) and _med2s_mjoint() (joint b-path, joint and
*      per-mediator signal flags), for _med2s_multi; _med2s_mpsib() (the
*      joint b's influence) and _med2s_mgrowthes() (joint-growth SEs), for
*      med2s_diag; _med2s_msens_eval() (b at a confounding vector, per
*      draw), for med2s_sens and med2s_report. med2s's own code, not
*      did2s's. Ported from med2s-py's multi.py (prototype); the existing
*      functions are unchanged.
* 1.1.0 (version string "1.1.0-2")  Weights in med2s_diag: _med2s_att() and
*      _med2s_growthes() take a weight variable name (wname, "" =
*      unweighted). Weighted, the second stage is weighted least squares
*      (ATT = weighted mean residual over the pseudo-treated rows; event-time
*      profile = weighted mean residual per event time) and the bread is
*      (X2'W X2)^-1; the scores of _med2s_hdfe_V/_S already carried s.w.
*      This is did2s's weighted first-stage-corrected VCV. Unweighted
*      arithmetic is unchanged (separate branch).
* 1.1.0  Weights: _med2s_fs() takes a weight variable name (wname) and passes
*      it to _med2s_setup(), whose weighted normal equations were already in
*      the did2s code but unused. Version string "1.1.0-1". The
*      identification screen stays unweighted: positive weights do not change
*      the row space of the untreated design.
* 1.0.0  First public release (2026-12-01 build: _med2s_d4es renamed
*      _med2s_growthes, version string "1.0.0-2"). Singleton screen: _med2s_peel_single() drops,
*      to a fixed point, untreated rows whose level in any absorb() dimension
*      has exactly one untreated row left (reghdfe convention).
*      Identification screen: _med2s_flag_unid()
*      finds treated rows whose counterfactual the untreated rows do not
*      identify (e.g. unit and period in different connected components of
*      the untreated rows), so med2s_firststage can drop them instead of
*      estimating them under an arbitrary normalization. One extra PCG solve
*      against a deterministic Weyl-sequence direction (no RNG state is
*      touched). The design-building half of _med2s_setup() is factored out
*      as _med2s_build(); arithmetic unchanged.
* dev 4.3  _med2s_growthes() takes the row-level influence of the adjusted b-path
*      (psib, built in med2s_diag) and adds its term to the NDE-slope SE:
*      NDE-slope = s_Y - b s_A, so its cluster score is the fixed-b score
*      minus s_A times b's cluster score (delta method). M8d measured the
*      fixed-b SE at .075 size where the shift grows .20 per period.
*      Returns also the fixed-b SE, b's SE and the covariance term.
* dev 4.2  Adds _med2s_hdfe_S() and _med2s_growthes() for med2s_diag's analytic
*      joint-growth test (event-time slopes of the a-path and the residual direct-
*      effect, with the Gardner/Butts first-stage-corrected cluster SE).
*
* Mata for med2s. Loaded on first use by _med2s_mata.ado (findfile + run), so
* no compiled library and no manual `run' is needed.
*
* ADAPTED FROM did2s (Copyright (c) Kyle Butts, MIT License; based on Gardner
* 2021), absorb() branch v0.12 of jemather/did2s_stata. The first-stage solver
* and the support screen are did2s's code except for names: every _d2s_*
* function, the _d2s_prob struct and the __d2s_* scalars carry a _med2s /
* __med2s prefix, so the package runs with or without did2s installed and
* cannot collide with any did2s version. Removed: the classic-path helpers and
* construct_V*, which med2s never called. Added: _med2s_fs() (void wrapper:
* residual only), _med2s_att() (placebo ATT with the Gardner/Butts first-
* stage-corrected cluster SE, used by med2s_diag), _med2s_hdfe_S() and
* _med2s_growthes() (dev 4.2), _med2s_build(), _med2s_flag_unid() and _med2s_peel_single() (1.0.0).
* See NOTICE for the did2s license.
*
* Solver notes (from did2s v0.10-0.12): the first-stage system is singular but
* consistent whenever every FE level has untreated support; CG from zero
* converges to the minimum-norm solution, and every solution gives the same
* fitted values on rows whose counterfactual is identified. Levels with no
* untreated support make the system inconsistent: the Stata side drops them
* first. Rows that are supported but not identified (disconnected components)
* get a fitted value that depends on the normalization: _med2s_flag_unid()
* finds them and the Stata side drops them too.
*------------------------------------------------------------------------------
version 14
capture mata mata drop _med2s_mata_ver()
capture mata mata drop _med2s_grpsum()
capture mata mata drop _med2s_flag_nosupp()
capture mata mata drop _med2s_Xv()
capture mata mata drop _med2s_XtWv()
capture mata mata drop _med2s_M0v()
capture mata mata drop _med2s_pcg()
capture mata mata drop _med2s_build()
capture mata mata drop _med2s_setup()
capture mata mata drop _med2s_flag_unid()
capture mata mata drop _med2s_peel_single()
capture mata mata drop _med2s_fs()
capture mata mata drop _med2s_hdfe_V()
capture mata mata drop _med2s_hdfe_S()
capture mata mata drop _med2s_att()
capture mata mata drop _med2s_growthes()
capture mata mata drop _med2s_prob()
capture mata mata drop _med2s_mmom()
capture mata mata drop _med2s_mquad()
capture mata mata drop _med2s_mjoint()
capture mata mata drop _med2s_mpsib()
capture mata mata drop _med2s_mgrowthes()
capture mata mata drop _med2s_msens_eval()
mata:

  string scalar _med2s_mata_ver()
  {
    return("1.1.0-3")
  }

  struct _med2s_prob {
    real scalar     N, q, D, k1, kfe, rmax
    real colvector  y, w, w0, treat, first_u, dprec, ends, beta1
    real matrix     Q, LEV, P2
    real rowvector  Ld, has0, eoff, elen, feoff
  }

  /* Group sums of the columns of x, given a sort order p and the group end
     positions (in sorted order). */
  real matrix _med2s_grpsum(real matrix x, real colvector p, real colvector ends)
  {
    real matrix out
    real colvector cs
    real scalar G, j

    G = rows(ends)
    out = J(G, cols(x), 0)
    for (j = 1; j <= cols(x); j++) {
      cs = quadrunningsum(x[p, j])
      if (G == 1) {
        out[., j] = cs[ends]
      }
      else {
        out[., j] = cs[ends] - (0 \ cs[ends[|1 \ G - 1|]])
      }
    }
    return(out)
  }

  /* Flag observations whose fixed-effect level has no untreated support in
     some dimension. Returns the count. */
  real scalar _med2s_flag_nosupp(string scalar fenames, string scalar treatname, string scalar tousename, string scalar wname, string scalar flagname)
  {
    string rowvector fes
    real colvector f, p, w, w0, treat, sw0g, supp, bad
    real matrix inf
    real scalar d, D, N, g, Lall

    fes = tokens(fenames)
    D = cols(fes)
    treat = st_data(., treatname, tousename)
    N = rows(treat)
    if (wname != "") {
      w = st_data(., wname, tousename)
    }
    else {
      w = J(N, 1, 1)
    }
    w0 = w :* (treat :== 0)
    bad = J(N, 1, 0)

    for (d = 1; d <= D; d++) {
      f = st_data(., fes[d], tousename)
      p = order(f, 1)
      inf = panelsetup(f[p], 1)
      Lall = rows(inf)
      sw0g = _med2s_grpsum(w0, p, inf[., 2])
      supp = sw0g :> 0
      for (g = 1; g <= Lall; g++) {
        if (supp[g] == 0) {
          bad[p[|inf[g, 1] \ inf[g, 2]|]] = J(inf[g, 2] - inf[g, 1] + 1, 1, 1)
        }
      }
    }
    st_store(., flagname, tousename, bad)
    return(sum(bad))
  }

  /* X1 * v */
  real matrix _med2s_Xv(struct _med2s_prob scalar s, real matrix v)
  {
    real matrix xv, vd
    real scalar d, off, m

    m = cols(v)
    if (s.q > 0) {
      xv = s.Q * v[|1, 1 \ s.q, m|]
    }
    else {
      xv = J(s.N, m, 0)
    }
    off = s.q
    for (d = 1; d <= s.D; d++) {
      vd = v[|off + 1, 1 \ off + s.Ld[d], m|] \ J(1, m, 0)
      xv = xv + vd[s.LEV[., d], .]
      off = off + s.Ld[d]
    }
    return(xv)
  }

  /* X1' * t */
  real matrix _med2s_XtWv(struct _med2s_prob scalar s, real matrix t)
  {
    real matrix out, g
    real colvector ends
    real scalar d

    if (s.q > 0) {
      out = cross(s.Q, t)
    }
    else {
      out = J(0, cols(t), 0)
    }
    for (d = 1; d <= s.D; d++) {
      ends = s.ends[|s.eoff[d] + 1 \ s.eoff[d] + s.elen[d]|]
      g = _med2s_grpsum(t, s.P2[., d], ends)
      if (s.has0[d] == 1) {
        g = g[|2, 1 \ rows(g), cols(g)|]
      }
      out = out \ g
    }
    return(out)
  }

  /* (X10' W X10) v */
  real matrix _med2s_M0v(struct _med2s_prob scalar s, real matrix v)
  {
    return(_med2s_XtWv(s, s.w0 :* _med2s_Xv(s, v)))
  }

  /* Jacobi-preconditioned conjugate gradients, one solve per column of C.
     Starting from zero keeps the iterates in the range of the operator, so a
     consistent singular system converges to the minimum-norm solution. A
     divergence guard stops runaway iterations on inconsistent systems. */
  real matrix _med2s_pcg(struct _med2s_prob scalar s, real matrix C, real scalar tol, real scalar maxiter)
  {
    real matrix B
    real colvector c, b, r, z, pp, Ap
    real scalar j, it, normc, rz, rznew, alpha, beta, relres, pAp

    B = J(s.k1, cols(C), 0)
    for (j = 1; j <= cols(C); j++) {
      c = C[., j]
      normc = sqrt(cross(c, c))
      if (normc <= 0) {
        continue
      }
      b = J(s.k1, 1, 0)
      r = c
      z = r :/ s.dprec
      pp = z
      rz = cross(r, z)
      relres = 1
      for (it = 1; it <= maxiter; it++) {
        Ap = _med2s_M0v(s, pp)
        pAp = cross(pp, Ap)
        if (pAp <= 0) {
          break
        }
        alpha = rz / pAp
        b = b + alpha * pp
        r = r - alpha * Ap
        relres = sqrt(cross(r, r)) / normc
        if (relres < tol) {
          break
        }
        if (relres > 1e6) {
          break
        }
        z = r :/ s.dprec
        rznew = cross(r, z)
        beta = rznew / rz
        pp = z + beta * pp
        rz = rznew
      }
      if (relres > s.rmax) {
        s.rmax = relres
      }
      B[., j] = b
    }
    return(B)
  }

  struct _med2s_prob scalar _med2s_build(string scalar qnames, string scalar fenames, string scalar treatname, string scalar tousename, string scalar wname)
  {
    struct _med2s_prob scalar s
    string rowvector fes
    real colvector f, p, sw0g, supp, gid, lev, ends, gg, dq
    real matrix inf
    real scalar d, g, Lall, L

    s.treat = st_data(., treatname, tousename)
    s.N = rows(s.treat)
    if (wname != "") {
      s.w = st_data(., wname, tousename)
    }
    else {
      s.w = J(s.N, 1, 1)
    }
    s.w0 = s.w :* (1 :- s.treat)

    if (qnames != "") {
      s.Q = st_data(., tokens(qnames), tousename)
      s.q = cols(s.Q)
    }
    else {
      s.Q = J(s.N, 0, 0)
      s.q = 0
    }

    fes = tokens(fenames)
    s.D = cols(fes)
    s.LEV  = J(s.N, s.D, .)
    s.P2   = J(s.N, s.D, .)
    s.Ld   = J(1, s.D, 0)
    s.has0 = J(1, s.D, 0)
    s.eoff = J(1, s.D, 0)
    s.elen = J(1, s.D, 0)
    s.feoff = J(1, s.D, 0)
    s.ends = J(0, 1, 0)
    s.rmax = 0

    for (d = 1; d <= s.D; d++) {
      f = st_data(., fes[d], tousename)
      p = order(f, 1)
      inf = panelsetup(f[p], 1)
      Lall = rows(inf)
      sw0g = _med2s_grpsum(s.w0, p, inf[., 2])
      supp = sw0g :> 0
      L = sum(supp)
      if (L == 0) {
        _error("med2s: a fixed effect has no levels with untreated observations")
      }
      gid = J(Lall, 1, 0)
      gid[selectindex(supp)] = (1::L)
      lev = J(s.N, 1, 0)
      for (g = 1; g <= Lall; g++) {
        lev[p[|inf[g, 1] \ inf[g, 2]|]] = J(inf[g, 2] - inf[g, 1] + 1, 1, gid[g])
      }
      s.Ld[d] = L
      s.LEV[., d] = lev + (lev :== 0) :* (L + 1)
      p = order(lev, 1)
      s.P2[., d] = p
      inf = panelsetup(lev[p], 1)
      s.has0[d] = (lev[p[1]] == 0)
      s.eoff[d] = rows(s.ends)
      s.elen[d] = rows(inf)
      s.ends = s.ends \ inf[., 2]
    }

    s.feoff[1] = 0
    for (d = 2; d <= s.D; d++) {
      s.feoff[d] = s.feoff[d - 1] + s.Ld[d - 1]
    }
    s.kfe = s.feoff[s.D] + s.Ld[s.D]
    s.k1  = s.q + s.kfe

    /* Jacobi preconditioner: diag(X10' W X10) */
    s.dprec = J(0, 1, 0)
    if (s.q > 0) {
      dq = colsum(s.w0 :* (s.Q :^ 2))'
      s.dprec = dq
    }
    for (d = 1; d <= s.D; d++) {
      ends = s.ends[|s.eoff[d] + 1 \ s.eoff[d] + s.elen[d]|]
      gg = _med2s_grpsum(s.w0, s.P2[., d], ends)
      if (s.has0[d] == 1) {
        gg = gg[|2, 1 \ rows(gg), 1|]
      }
      s.dprec = s.dprec \ gg
    }
    s.dprec = s.dprec + (s.dprec :<= 0)

    return(s)
  }

  struct _med2s_prob scalar _med2s_setup(string scalar yname, string scalar qnames, string scalar fenames, string scalar treatname, string scalar tousename, string scalar wname, real scalar tol, real scalar maxiter, string scalar adjname)
  {
    struct _med2s_prob scalar s
    real colvector c1, beta, u

    s = _med2s_build(qnames, fenames, treatname, tousename, wname)
    s.y = st_data(., yname, tousename)

    /* Stage 1 */
    c1 = _med2s_XtWv(s, s.w0 :* s.y)
    beta = _med2s_pcg(s, c1, tol, maxiter)
    s.beta1 = beta

    u = s.y - _med2s_Xv(s, beta)
    st_store(., adjname, tousename, u)
    s.first_u = u :* (1 :- s.treat)

    st_numscalar("__med2s_rmax", s.rmax)
    return(s)
  }

  /* med2s wrapper: first-stage residual only (the struct is discarded).
     1.1.0: wname = weight variable ("" = unweighted); the untreated rows
     are fitted by weighted least squares, X0'W X0 b = X0'W y. */
  void _med2s_fs(string scalar yname, string scalar qnames, string scalar fenames, string scalar treatname, string scalar tousename, string scalar wname, real scalar tol, real scalar maxiter, string scalar adjname)
  {
    struct _med2s_prob scalar s
    s = _med2s_setup(yname, qnames, fenames, treatname, tousename, wname, tol, maxiter, adjname)
  }

  /* 1.0.0: identification screen. A treated row's counterfactual x_i'beta
     is identified iff x_i lies in the row space of the untreated design X0.
     For a direction v, b = PCG solution of (X0'X0) b = X0'X0 v from zero is
     v's projection onto that row space, so n = v - b is a null-space
     direction: x_i'n = 0 (to solver precision) on every identified row and,
     for a generic v, nonzero on every unidentified one. Two deterministic
     Weyl-sequence directions (frac(j*alpha) - 1/2, alpha = golden ratio and
     sqrt(2) conjugates) stand in for random draws, so Stata's RNG state is
     untouched. A treated row is flagged when |x_i'n| > 1e-7 (max_i |x_i'v|
     + 1). Writes 1/0 to flagname on the touse rows; returns the count. */
  real scalar _med2s_flag_unid(string scalar qnames, string scalar fenames, string scalar treatname, string scalar tousename, real scalar tol, real scalar maxiter, string scalar flagname)
  {
    struct _med2s_prob scalar s
    real colvector v, b, xn, xv, flag, j
    real rowvector alphas
    real scalar r, scale

    s = _med2s_build(qnames, fenames, treatname, tousename, "")
    flag = J(s.N, 1, 0)
    alphas = (0.6180339887498949, 0.41421356237309515)
    j = (1::s.k1)
    for (r = 1; r <= 2; r++) {
      v = mod(j * alphas[r], 1) :- 0.5
      b = _med2s_pcg(s, _med2s_M0v(s, v), tol, maxiter)
      xv = _med2s_Xv(s, v)
      xn = _med2s_Xv(s, v - b)
      scale = max(abs(xv)) + 1
      flag = flag :| ((s.treat :== 1) :& (abs(xn) :> 1e-7 * scale))
    }
    st_store(., flagname, tousename, flag)
    return(sum(flag))
  }

  /* 1.0.0: singleton screen. Among the untreated touse rows, flag every row
     whose level in some absorb() dimension has exactly one untreated row
     left, drop it, and repeat until no level is a singleton (removal
     cascades across dimensions; the fixed point does not depend on order).
     Writes 1 to flagname on the peeled rows (treated rows are never flagged
     here: those that lose their untreated support are dropped afterwards by
     the support screen). Returns the number of rows peeled. */
  real scalar _med2s_peel_single(string scalar fenames, string scalar treatname, string scalar tousename, string scalar flagname)
  {
    string rowvector fes
    pointer(real colvector) rowvector P, E, L
    real colvector keep, keep0, drop, cnt, f, p, lev
    real matrix inf
    real scalar d, D, N, g, total

    fes = tokens(fenames)
    D = cols(fes)
    keep0 = (st_data(., treatname, tousename) :== 0)
    keep = keep0
    N = rows(keep)
    P = E = L = J(1, D, NULL)
    for (d = 1; d <= D; d++) {
      f = st_data(., fes[d], tousename)
      p = order(f, 1)
      inf = panelsetup(f[p], 1)
      lev = J(N, 1, .)
      for (g = 1; g <= rows(inf); g++) {
        lev[p[|inf[g, 1] \ inf[g, 2]|]] = J(inf[g, 2] - inf[g, 1] + 1, 1, g)
      }
      /* &(x :+ 0) points at a fresh copy; &(x) would alias the loop
         variable, so every dimension would share the last one's arrays */
      P[d] = &(p :+ 0)
      E[d] = &(inf[., 2] :+ 0)
      L[d] = &(lev :+ 0)
    }
    total = 0
    do {
      drop = J(N, 1, 0)
      for (d = 1; d <= D; d++) {
        cnt = _med2s_grpsum(keep, *P[d], *E[d])
        drop = drop :| (keep :& (cnt[*L[d]] :== 1))
      }
      keep = keep :& !drop
      total = total + sum(drop)
    } while (sum(drop) > 0)
    st_store(., flagname, tousename, keep0 :& !keep)
    return(total)
  }

  /* Corrected VCV (did2s _d2s_hdfe_V), taking the second-stage regressors,
     residuals and cluster ids as matrices rather than variable names.
       B = (X10'WX10)^- X1'W X2 ; Z = X1 B
       S = X2 .* (w u2) - Z .* (w u1)
       V = (X2'WX2)^-1 [sum_g S_g' S_g] (X2'WX2)^-1                       */
  real matrix _med2s_hdfe_V(struct _med2s_prob scalar s, real matrix X2, real colvector u2, real colvector clv, real scalar tol, real scalar maxiter)
  {
    real matrix C, B, Z, S, A, info, meat, bread
    real colvector p
    real scalar k2, G, g

    k2  = cols(X2)
    C = _med2s_XtWv(s, s.w :* X2)
    B = _med2s_pcg(s, C, tol, maxiter)
    Z = _med2s_Xv(s, B)

    S = (X2 :* (s.w :* u2)) - (Z :* (s.w :* s.first_u))

    p    = order(clv, 1)
    S    = S[p, .]
    info = panelsetup(clv[p], 1)
    G    = rows(info)
    A = J(G, k2, 0)
    for (g = 1; g <= G; g++) {
      A[g, .] = colsum(panelsubmatrix(S, g, info))
    }

    meat  = cross(A, A)
    bread = invsym(cross(X2, s.w, X2))
    return(bread * meat * bread)
  }

  /* 4.2: the row-level score matrix S of _med2s_hdfe_V (same three lines),
     returned before clustering so that scores from two first stages (Y and
     M) can be combined linearly before the cluster sums are taken. */
  real matrix _med2s_hdfe_S(struct _med2s_prob scalar s, real matrix X2, real colvector u2, real scalar tol, real scalar maxiter)
  {
    real matrix C, B, Z

    C = _med2s_XtWv(s, s.w :* X2)
    B = _med2s_pcg(s, C, tol, maxiter)
    Z = _med2s_Xv(s, B)
    return((X2 :* (s.w :* u2)) - (Z :* (s.w :* s.first_u)))
  }

  /* Placebo ATT: did2s with second stage = the (pseudo-)treatment dummy alone.
     b = mean of the first-stage residual over treated rows; se from the
     first-stage-corrected cluster VCV. Returns (b, se, G, rmax). */
  real rowvector _med2s_att(string scalar yname, string scalar qnames, string scalar fenames, string scalar treatname, string scalar tousename, string scalar clname, string scalar wname, real scalar tol, real scalar maxiter, string scalar adjname)
  {
    struct _med2s_prob scalar s
    real colvector u, u2, clv, D
    real matrix V
    real scalar b

    s = _med2s_setup(yname, qnames, fenames, treatname, tousename, wname, tol, maxiter, adjname)
    u   = st_data(., adjname, tousename)
    clv = st_data(., clname, tousename)
    D   = s.treat
    if (wname == "") {
      b = cross(D, u) / cross(D, D)
    }
    else {
      b = cross(D, s.w, u) / cross(D, s.w, D)
    }
    u2  = u - b * D
    V   = _med2s_hdfe_V(s, D, u2, clv, tol, maxiter)
    return((b, sqrt(V[1, 1]), rows(uniqrows(clv)), s.rmax))
  }

  /* 4.2/4.3: the analytic joint-growth test. An event study of the first-stage residuals of Y
     and M (second stage = one dummy per kept event time, no constant, as in
     did2s) gives beta_Y and beta_M, the event-time profiles. Each slope is the
     linear contrast w'beta with w_e = (e - ebar) / sum (e - ebar)^2, which is
     exactly the unweighted regression slope over event times that med2s_diag reports:
       a-slope   s_A = w' beta_M
       NDE-slope s_N = w' beta_Y - b s_A
     Scores: the did2s first-stage-corrected cluster scores of each first
     stage, combined before clustering (S_Y - b S_M), carry the Y and M
     estimation errors and their covariance:
       var(w'beta) = || A (X2'X2)^-1 w ||^2,   A = cluster sums of S.
     4.3: psibname holds each row's influence on b (treated and placebo
     moment rows; see med2s_diag's _med2s_bpsi). The NDE-slope cluster
     score becomes  gn_g - s_A * psib_g  (delta method in b). With
     psibname == "" the 4.2 fixed-b SE is returned in both positions.
     etname holds the event time on the rows the test keeps, missing elsewhere.
     Returns (a_slope, a_se, nde_slope, nde_se, K, G, rmax,
              nde_se_fixed, b_se, nde_bcov)
     where nde_bcov = sum_g gn_g * psib_g (so nde_se^2 = nde_se_fixed^2
     + s_A^2 b_se^2 - 2 s_A nde_bcov). */
  real rowvector _med2s_growthes(string scalar yname, string scalar mname, string scalar qy, string scalar qm, string scalar fenames, string scalar treatname, string scalar tousename, string scalar clname, string scalar etname, string scalar wname, real scalar b, real scalar tol, real scalar maxiter, string scalar adjy, string scalar adjm, string scalar psibname)
  {
    struct _med2s_prob scalar sy, sm
    real colvector uy, um, et, lev, clv, p, w, bw, betay, betam, u2y, u2m, ga, gn, psib, pb, gnf
    real matrix X2, bread, SY, SM, info, AY, AM, AN
    real scalar N, K, k, G, g, rmax, sa, sn, bse, bcov

    sy = _med2s_setup(yname, qy, fenames, treatname, tousename, wname, tol, maxiter, adjy)
    rmax = sy.rmax
    sm = _med2s_setup(mname, qm, fenames, treatname, tousename, wname, tol, maxiter, adjm)
    if (sm.rmax > rmax) {
      rmax = sm.rmax
    }
    uy = st_data(., adjy, tousename)
    um = st_data(., adjm, tousename)
    et = st_data(., etname, tousename)
    N  = rows(uy)
    lev = uniqrows(select(et, et :< .))
    K = rows(lev)
    if (K < 3) {
      return((., ., ., ., K, ., rmax, ., ., .))
    }
    X2 = J(N, K, 0)
    for (k = 1; k <= K; k++) {
      X2[., k] = (et :== lev[k])
    }
    if (wname == "") {
      bread = invsym(cross(X2, X2))
      betay = bread * cross(X2, uy)
      betam = bread * cross(X2, um)
    }
    else {
      bread = invsym(cross(X2, sy.w, X2))
      betay = bread * cross(X2, sy.w, uy)
      betam = bread * cross(X2, sy.w, um)
    }
    u2y = uy - X2 * betay
    u2m = um - X2 * betam
    SY = _med2s_hdfe_S(sy, X2, u2y, tol, maxiter)
    if (sy.rmax > rmax) {
      rmax = sy.rmax
    }
    SM = _med2s_hdfe_S(sm, X2, u2m, tol, maxiter)
    if (sm.rmax > rmax) {
      rmax = sm.rmax
    }
    if (psibname != "") {
      psib = st_data(., psibname, tousename)
      _editmissing(psib, 0)
    }
    else {
      psib = J(N, 1, 0)
    }

    clv  = st_data(., clname, tousename)
    p    = order(clv, 1)
    info = panelsetup(clv[p], 1)
    G    = rows(info)
    SY = SY[p, .]
    SM = SM[p, .]
    psib = psib[p]
    AY = J(G, K, 0)
    AM = J(G, K, 0)
    pb = J(G, 1, 0)
    for (g = 1; g <= G; g++) {
      AY[g, .] = colsum(panelsubmatrix(SY, g, info))
      AM[g, .] = colsum(panelsubmatrix(SM, g, info))
      pb[g]    = colsum(panelsubmatrix(psib, g, info))
    }

    w  = lev :- mean(lev)
    w  = w / cross(w, w)
    bw = bread * w
    sa = cross(w, betam)
    sn = cross(w, betay - b * betam)
    AN = AY - b * AM
    ga  = AM * bw
    gnf = AN * bw
    gn  = gnf - sa * pb
    bse  = sqrt(cross(pb, pb))
    bcov = cross(gnf, pb)
    if (psibname == "") {
      bse  = .
      bcov = .
    }
    return((sa, sqrt(cross(ga, ga)), sn, sqrt(cross(gn, gn)), K, G, rmax, sqrt(cross(gnf, gnf)), bse, bcov))
  }


  /* ---------------------------------------------------------------------
     Several mediators (1.1.0-3; med2s's own code, ported from med2s-py
     multi.py). Not did2s code.
     --------------------------------------------------------------------- */

  /* Within-unit moments of (y, M) on the rows of `rows', as _med2s_pmom for
     each pair: unit means out (weighted means if w), then x partialled out by
     (weighted) least squares, as areg. c = R'W ry/df, S = R'W R/df, with
     df = n - units - #x (weighted: sum w - sum_units mean w - #x mean w).
     Returns 0 when there are no rows or df <= 0; then c, S, R are missing.
     R (n x K) and ry are the partialled values, w the row weights (1s);
     all three are returned. */
  real scalar _med2s_mmom(string scalar yv, string scalar mv, string scalar rows,
                          string scalar unitv, string scalar xv, string scalar wv,
                          real colvector c, real matrix S, real scalar df,
                          real matrix R, real colvector w, real colvector ry)
  {
    real colvector y, u, p, ends, g, sw, uw
    real matrix M, X, Z, mu, B
    real scalar n, K, nx, nu, W, dfr

    K = cols(tokens(mv))
    c = J(K, 1, .)
    S = J(K, K, .)
    df = .
    R = J(0, K, .)
    ry = J(0, 1, .)
    y = st_data(., yv, rows)
    n = rows(y)
    if (n == 0) return(0)
    M = st_data(., mv, rows)
    u = st_data(., unitv, rows)
    w = (wv == "" ? J(n, 1, 1) : st_data(., wv, rows))
    nx = 0
    if (xv != "") {
      X = st_data(., xv, rows)
      nx = cols(X)
    }
    p = order(u, 1)
    if (n == 1) {
      ends = 1
      g = 1
    }
    else {
      ends = selectindex((u[p][|2 \ n|] :!= u[p][|1 \ n - 1|]) \ 1)
      g = J(n, 1, .)
      g[p] = runningsum(1 \ (u[p][|2 \ n|] :!= u[p][|1 \ n - 1|]))
    }
    nu = rows(ends)
    Z = (y, M)
    if (nx) Z = Z, X
    sw = _med2s_grpsum(w, p, ends)
    mu = _med2s_grpsum(Z :* w, p, ends) :/ sw
    Z = Z - mu[g, .]
    if (nx) {
      X = Z[., (K + 2)..(K + 1 + nx)]
      B = invsym(quadcross(X, w, X)) * quadcross(X, w, Z[., 1..(K + 1)])
      Z = Z[., 1..(K + 1)] - X * B
    }
    ry = Z[., 1]
    R = Z[., 2..(K + 1)]
    dfr = n - nu - nx
    df = dfr
    if (wv != "") {
      W = quadsum(w)
      uw = sw :/ _med2s_grpsum(J(n, 1, 1), p, ends)
      df = W - quadsum(uw) - nx * W / n
    }
    if (!(dfr > 0 & df > 0)) {
      df = .
      return(0)
    }
    c = quadcross(R, w, ry) / df
    S = quadcross(R, w, R) / df
    return(1)
  }

  /* Clustered SE of u'(S1 - S0)u from the row influence of the moments, as
     _med2s_sigse: w(q - m)/df on treated rows minus the same on placebo rows,
     q = (r'u)^2, m the (weighted) mean of q; summed within clusters,
     se = sqrt(G/(G-1) sum z_g^2). Returns (se, G). */
  real rowvector _med2s_mquad(real matrix R1, real matrix R0, real scalar df1,
                              real scalar df0, real colvector u, real colvector w1,
                              real colvector w0, real colvector cl1, real colvector cl0)
  {
    real colvector q1, q0, z, cl, p, ends, zg
    real scalar G, n

    q1 = (R1 * u):^2
    q0 = (R0 * u):^2
    z = (w1 :* (q1 :- quadsum(w1 :* q1) / quadsum(w1))) / df1 \
        -(w0 :* (q0 :- quadsum(w0 :* q0) / quadsum(w0))) / df0
    cl = cl1 \ cl0
    n = rows(cl)
    p = order(cl, 1)
    if (n == 1) ends = 1
    else ends = selectindex((cl[p][|2 \ n|] :!= cl[p][|1 \ n - 1|]) \ 1)
    zg = _med2s_grpsum(z, p, ends)
    G = rows(zg)
    return((G > 1 ? sqrt(G / (G - 1) * quadcross(zg, zg)) : .), G)
  }

  /* Joint placebo-adjusted b-path for K mediators. Treated rows: y1, m1 on
     rows1; placebo rows: y0, m0 (refitted residuals) on rows0; cl a numeric
     cluster id. b = (S1 - S0)^-1 (c1 - c0), only when S1 - S0 is positive
     definite (lambda_min > 1e-10 lambda_max and > 0; the scalar rule v1 > v0
     when K = 1). Joint flag: lambda_min / se, se by the delta method v'(dD)v,
     v the eigenvector of lambda_min. Per-mediator flag: s_k = 1/[(S1-S0)^-1]_kk
     (the Schur complement), se_k = s_k^2 x the SE of u'(dD)u, u = column k of
     (S1 - S0)^-1. outnames: eight Stata matrix names, written as
     S1, S0, c1, c0 (only when both sets of moments exist), b (K x 1), sig
     (K x 3: s_k, se_k, t_k), ssh (K x 1 signal shares) and J = (lambda_min,
     se, t, G, pd, ok), ok = 1 when both sets of moments exist. */
  void _med2s_mjoint(string scalar y1, string scalar m1, string scalar rows1,
                     string scalar y0, string scalar m0, string scalar rows0,
                     string scalar unitv, string scalar xv, string scalar wv,
                     string scalar clv, string scalar outnames)
  {
    real colvector c1, c0, w1, w0, cl1, cl0, b, L, ssh, dS1, u, ry1, ry0
    real matrix S1, S0, R1, R0, Dm, V, Dinv, sig
    real scalar df1, df0, K, ok1, ok0, k, j, lam, pd, se, G, t, sk
    real rowvector qs
    string rowvector nm

    nm = tokens(outnames)
    K = cols(tokens(m1))
    b = J(K, 1, .)
    sig = J(K, 3, .)
    ssh = J(K, 1, .)
    ok1 = _med2s_mmom(y1, m1, rows1, unitv, xv, wv, c1, S1, df1, R1, w1, ry1)
    ok0 = _med2s_mmom(y0, m0, rows0, unitv, xv, wv, c0, S0, df0, R0, w0, ry0)
    lam = .
    se = .
    G = .
    t = .
    pd = .
    if (ok1 & ok0) {
      st_matrix(nm[1], S1)
      st_matrix(nm[2], S0)
      st_matrix(nm[3], c1)
      st_matrix(nm[4], c0)
      cl1 = st_data(., clv, rows1)
      cl0 = st_data(., clv, rows0)
      Dm = S1 - S0
      dS1 = diagonal(S1)
      for (k = 1; k <= K; k++) {
        if (dS1[k] > 0) ssh[k] = 1 - S0[k, k] / dS1[k]
      }
      V = .
      L = .
      symeigensystem((Dm + Dm') / 2, V, L)
      j = 1
      for (k = 2; k <= K; k++) {
        if (L[k] < L[j]) j = k
      }
      lam = L[j]
      pd = (lam > 1e-10 * max((max(L), 0)) & lam > 0)
      if (pd) b = lusolve(Dm, c1 - c0)
      qs = _med2s_mquad(R1, R0, df1, df0, V[., j], w1, w0, cl1, cl0)
      se = qs[1]
      G = qs[2]
      if (se < . & se > 0) t = lam / se
      Dinv = luinv(Dm)
      if (!hasmissing(Dinv)) {
        for (k = 1; k <= K; k++) {
          u = Dinv[., k]
          sk = 1 / Dinv[k, k]
          qs = _med2s_mquad(R1, R0, df1, df0, u, w1, w0, cl1, cl0)
          sig[k, 1] = sk
          sig[k, 2] = sk^2 * qs[1]
          if (sig[k, 2] < . & sig[k, 2] > 0) sig[k, 3] = sk / sig[k, 2]
        }
      }
    }
    st_matrix(nm[5], b)
    st_matrix(nm[6], sig)
    st_matrix(nm[7], ssh)
    st_matrix(nm[8], (lam, se, t, G, pd, ok1 & ok0))
  }


  /* Row influence of the joint adjusted b on itself, for the joint-growth
     test's NDE-slope SE (med2s_diag with several mediators; as _med2s_bpsi
     for one): psi_b = (S1 - S0)^-1 [w (r (r_y - r'b) - m)] / df on treated
     rows, minus the same on placebo rows, m the (weighted) mean, b rebuilt
     here. Stores the K columns in the variables psinames (on rows1 and rows0;
     the caller sets 0 elsewhere). Returns b (K x 1; missing, and nothing
     stored, unless S1 - S0 is positive definite). */
  real colvector _med2s_mpsib(string scalar y1, string scalar m1, string scalar rows1,
                              string scalar y0, string scalar m0, string scalar rows0,
                              string scalar unitv, string scalar xv, string scalar wv,
                              string scalar psinames)
  {
    real colvector c1, c0, w1, w0, ry1, ry0, b
    real matrix S1, S0, R1, R0, Dm, Dinv, z1, z0, P
    real scalar df1, df0, K
    string rowvector pn

    pn = tokens(psinames)
    K = cols(tokens(m1))
    b = J(K, 1, .)
    if (!_med2s_mmom(y1, m1, rows1, unitv, xv, wv, c1, S1, df1, R1, w1, ry1)) return(b)
    if (!_med2s_mmom(y0, m0, rows0, unitv, xv, wv, c0, S0, df0, R0, w0, ry0)) return(b)
    Dm = S1 - S0
    if (min(symeigenvalues((Dm + Dm') / 2)) <= 0) return(b)
    b = lusolve(Dm, c1 - c0)
    Dinv = luinv(Dm)
    z1 = R1 :* (ry1 - R1 * b)
    z0 = R0 :* (ry0 - R0 * b)
    z1 = w1 :* (z1 :- quadcolsum(w1 :* z1) / quadsum(w1))
    z0 = w0 :* (z0 :- quadcolsum(w0 :* z0) / quadsum(w0))
    P = z1 * Dinv / df1
    st_store(., pn, rows1, P)
    P = -(z0 * Dinv) / df0
    st_store(., pn, rows0, P)
    return(b)
  }

  /* The joint-growth slopes' first-stage-corrected cluster SEs with several
     mediators (as _med2s_growthes for one). One event study per variable on
     the rows of tousename (one dummy per event time in etname); the NDE
     profile is total - sum_k b_k a_k, so its cluster score is the fixed-b
     score minus sum_k s_A,k x b_k's score (psinames, from _med2s_mpsib).
     bname: a K x 1 Stata matrix. adjm, psinames: K names each. Returns
     (nde_slope, nde_se, nde_se_fixed, G, ne, rmax, then for each k:
     a_slope_k, a_se_k, b_se_k, nde_bcov_k). */
  real rowvector _med2s_mgrowthes(string scalar yname, string scalar mnames, string scalar qy,
                                  string scalar qm, string scalar fenames, string scalar treatname,
                                  string scalar tousename, string scalar clname, string scalar etname,
                                  string scalar wname, string scalar bname, real scalar tol,
                                  real scalar maxiter, string scalar adjy, string scalar adjms,
                                  string scalar psinames)
  {
    struct _med2s_prob scalar sy, sm
    real colvector uy, um, et, lev, clv, p, w, bw, betay, betam, b, gnf, gn, pb, sa, ga
    real matrix X2, bread, SY, SM, info, AY, AN, PS, out
    real scalar N, K, ne, k, G, g, rmax, sn
    string rowvector mn, am, pn

    mn = tokens(mnames)
    am = tokens(adjms)
    pn = tokens(psinames)
    K = cols(mn)
    b = st_matrix(bname)
    sy = _med2s_setup(yname, qy, fenames, treatname, tousename, wname, tol, maxiter, adjy)
    rmax = sy.rmax
    uy = st_data(., adjy, tousename)
    et = st_data(., etname, tousename)
    N  = rows(uy)
    lev = uniqrows(select(et, et :< .))
    ne = rows(lev)
    if (ne < 3) return((., ., ., ., ne, rmax, J(1, 4 * K, .)))
    X2 = J(N, ne, 0)
    for (k = 1; k <= ne; k++) {
      X2[., k] = (et :== lev[k])
    }
    if (wname == "") bread = invsym(cross(X2, X2))
    else bread = invsym(cross(X2, sy.w, X2))
    if (wname == "") betay = bread * cross(X2, uy)
    else betay = bread * cross(X2, sy.w, uy)
    SY = _med2s_hdfe_S(sy, X2, uy - X2 * betay, tol, maxiter)
    if (sy.rmax > rmax) rmax = sy.rmax

    clv  = st_data(., clname, tousename)
    p    = order(clv, 1)
    info = panelsetup(clv[p], 1)
    G    = rows(info)
    AY = J(G, ne, 0)
    SY = SY[p, .]
    for (g = 1; g <= G; g++) {
      AY[g, .] = colsum(panelsubmatrix(SY, g, info))
    }
    w  = lev :- mean(lev)
    w  = w / cross(w, w)
    bw = bread * w
    sn = cross(w, betay)
    AN = AY
    PS = J(G, K, 0)
    sa = J(K, 1, .)
    out = J(1, 4 * K, .)
    for (k = 1; k <= K; k++) {
      sm = _med2s_setup(mn[k], qm, fenames, treatname, tousename, wname, tol, maxiter, am[k])
      if (sm.rmax > rmax) rmax = sm.rmax
      um = st_data(., am[k], tousename)
      if (wname == "") betam = bread * cross(X2, um)
      else betam = bread * cross(X2, sm.w, um)
      SM = _med2s_hdfe_S(sm, X2, um - X2 * betam, tol, maxiter)
      if (sm.rmax > rmax) rmax = sm.rmax
      SM = SM[p, .]
      pb = st_data(., pn[k], tousename)
      _editmissing(pb, 0)
      pb = pb[p]
      for (g = 1; g <= G; g++) {
        AN[g, .] = AN[g, .] - b[k] * colsum(panelsubmatrix(SM, g, info))
        PS[g, k] = colsum(panelsubmatrix(pb, g, info))
      }
      sa[k] = cross(w, betam)
      sn = sn - b[k] * sa[k]
      ga = J(G, 1, 0)
      for (g = 1; g <= G; g++) {
        ga[g] = colsum(panelsubmatrix(SM, g, info)) * bw
      }
      out[4 * k - 3] = sa[k]
      out[4 * k - 2] = sqrt(cross(ga, ga))
      out[4 * k - 1] = sqrt(cross(PS[., k], PS[., k]))
    }
    gnf = AN * bw
    gn  = gnf - PS * sa
    for (k = 1; k <= K; k++) {
      out[4 * k] = cross(gnf, PS[., k])
    }
    return((sn, sqrt(cross(gn, gn)), sqrt(cross(gnf, gnf)), G, ne, rmax, out))
  }


  /* med2s_sens with several mediators (pi = 0): on the draws in memory
     (med2s_ci's saving() file), b(kappa) = (S1 - S0)^-1 (c1 - c0 - kappa) per
     draw, defined only when every variable is present, every v1_k = S1_kk > 0
     and S1 - S0 is positive definite (lambda_min > 1e-10 lambda_max, > 0).
     kapname: a K x 1 Stata matrix. Stores NIE, NDE and NIE_1..NIE_K in the
     K + 2 variables outvars (missing where b is undefined). */
  void _med2s_msens_eval(real scalar K, string scalar kapname, string scalar outvars)
  {
    real matrix S1, S0, C1, C0, A, OUT, Dm
    real colvector tot, kap, L, b, dc
    real scalar B, i, j, l, ok
    string rowvector on

    on = tokens(outvars)
    kap = st_matrix(kapname)
    tot = st_data(., "total")
    B = rows(tot)
    S1 = J(B, K * K, .)
    S0 = J(B, K * K, .)
    for (j = 1; j <= K; j++) {
      for (l = j; l <= K; l++) {
        S1[., (j - 1) * K + l] = st_data(., "S1_" + strofreal(j) + strofreal(l))
        S0[., (j - 1) * K + l] = st_data(., "S0_" + strofreal(j) + strofreal(l))
        S1[., (l - 1) * K + j] = S1[., (j - 1) * K + l]
        S0[., (l - 1) * K + j] = S0[., (j - 1) * K + l]
      }
    }
    C1 = J(B, K, .)
    C0 = J(B, K, .)
    A  = J(B, K, .)
    for (j = 1; j <= K; j++) {
      C1[., j] = st_data(., "c1_" + strofreal(j))
      C0[., j] = st_data(., "c0_" + strofreal(j))
      A[., j]  = st_data(., "a_" + strofreal(j))
    }
    OUT = J(B, K + 2, .)
    for (i = 1; i <= B; i++) {
      ok = !hasmissing(S1[i, .]) & !hasmissing(S0[i, .]) & !hasmissing(C1[i, .]) &
           !hasmissing(C0[i, .]) & !hasmissing(A[i, .]) & tot[i] < .
      if (!ok) continue
      Dm = rowshape(S1[i, .], K) - rowshape(S0[i, .], K)
      if (min(diagonal(rowshape(S1[i, .], K))) <= 0) continue
      L = symeigenvalues((Dm + Dm') / 2)'
      if (!(min(L) > 0 & min(L) > 1e-10 * max((max(L), 0)))) continue
      dc = (C1[i, .] - C0[i, .])' - kap
      b = lusolve(Dm, dc)
      if (hasmissing(b)) continue
      OUT[i, 3..(K + 2)] = A[i, .] :* b'
      OUT[i, 1] = quadsum(OUT[i, 3..(K + 2)])
      OUT[i, 2] = tot[i] - OUT[i, 1]
    }
    st_store(., on, OUT)
  }

end
