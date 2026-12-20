################################################################################
# AIPW-trunc estimators of Lambda_j^a(t), j = 1, 2, 3, a = 0, 1, and of the CIFs,
# for semi-competing risks data under covariate-dependent left truncation and right
# censoring, together with the IPW, naive and full data estimators.
#
# Notation follows the Appendix of the paper: omega, W (for Lambda1, Lambda2) and
# omega3, W3, V3 (for Lambda3), with the truncation augmentation terms m1-m4. The data,
# the nuisance parameters and the naming conventions are as in trunc_nuisance.R; in
# particular, nuisance denotes the list returned by nuisance_trunc.
################################################################################


#' Jumps of the estimated cumulative transition rates for one arm
#'
#' Computes the jumps of `Lambda_j^a`, `j = 1, 2, 3`, on `grid[1:kmax]` by solving the
#' AIPW-trunc estimating equations at each grid point, together with the IPW and
#' naive estimators. Each estimating equation is linear in the jump, so the jump is
#' a ratio of a weighted sum over subjects (numerator) to another (denominator). The
#' AIPW-trunc numerator and denominator are the IPW ones plus augmentation terms.
#' For `Lambda_3`, the augmentation terms are computed by `trunc_aug_cpp()`.
#'
#' @param data Data frame, cleaned data with `n` rows.
#' @param grid Numeric vector, the sorted unique values of `(Q, X1, X2)` in `data`,
#'   of length `m`.
#' @param nuisance List returned by `nuisance_trunc()` for the subjects in `data`.
#' @param a Integer scalar, the treatment arm, 0 or 1.
#' @param kmax Integer scalar in `1, ..., m`, the number of grid points at which the
#'   jumps are computed, i.e., the grid points up to the largest time of interest;
#'   later jumps are not needed for the estimands. The nuisance estimates are still
#'   on the full grid, since, e.g., `G(X1)` and `C(X1)` may be needed beyond it.
#' @param weights Nonnegative numeric vector of observation weights, one per row of
#'   `data`.
#' @param S_min Numeric scalar in `(0, 1)`, lower bound of `S(t | A, Z)` in
#'   denominators.
#' @param G_min Numeric scalar in `(0, 1)`, lower bound of `G(t | A, Z)` in
#'   denominators.
#' @param trunc_aug Logical scalar; if `FALSE`, the `AIPW` element drops the
#'   augmentation for truncation (the terms with `m1`-`m4`, i.e., `m1` and `m2` in `W`
#'   and `W3`, and `V3`), keeping the IPW terms and the augmentation for treatment
#'   `(1 - 1(A = a)/pi_a(Z))/G(X1 | A, Z)`: AIPTW with inverse truncation weights, which
#'   is not robust to a misspecified `G`.
#' @return A list with elements `AIPW`, `IPW` and `naive`, each a `kmax x 3` numeric
#'   matrix of jumps (columns: `Lambda1`, `Lambda2`, `Lambda3`). A jump may be `NaN`
#'   where its denominator is 0, e.g., beyond the last event.
#' @noRd
dLambda_trunc = function(data, grid, nuisance, a, kmax, weights, S_min, G_min,
                         trunc_aug = TRUE){
  n = nrow(data)
  m = length(grid)
  # target time indices: grid[1:kmax] are the grid points up to the largest time of
  # interest, so the estimator matrices below are n x kmax rather than n x m
  k_seq = 1:kmax
  # grid indices of the observed times
  index_Q = match(data$Q, grid)
  index_X1 = match(data$X1, grid)
  index_X2 = match(data$X2, grid)
  # the nuisance matrices must be on the same grid as data, with one row per subject
  if (anyNA(c(index_Q, index_X1, index_X2))) {
    stop('grid must contain every observed Q, X1 and X2!')
  }
  if (!identical(dim(nuisance$G), c(n, m))) {
    stop('The nuisance estimates do not match data and grid: expected ', n, ' x ', m,
         ' matrices, got ', paste(dim(nuisance$G), collapse = ' x '), '!')
  }
  # value of an n x m matrix M at a subject-specific grid index j_i for each row i
  at_index = function(M, j) M[cbind(1:n, j)]
  # n x kmax matrix whose (i, k) entry is the grid index k; all rows are the same,
  # and comparing it with a length-n vector such as index_Q compares subject i's
  # index with every target time in row i
  index_matrix = matrix(k_seq, n, kmax, byrow = T)

  # S(t | a, Z) for a = 0, 1
  S_arm = map(1:2, ~exp(-nuisance$Lambda1[[.x]] - nuisance$Lambda2[[.x]]))
  # S(t | A, Z) at each subject's observed treatment: arm 0 values, with the rows of
  # A = 1 replaced by arm 1 values
  S_obs = S_arm[[1]]
  S_obs[data$A == 1, ] = S_arm[[2]][data$A == 1, ]
  # S(t | a, Z) for the arm of interest
  S_a = S_arm[[a + 1]]
  # Only quantities used as divisors are bounded below (S_min, G_min), to guard
  # against near-violations of positivity. S_a is not bounded: here it only enters
  # numerators as the mass S(u- | a, Z) dLambda(u | a, Z), where flooring would add
  # bias; trunc_aug_cpp() bounds S itself where it divides by it.
  S_obs_bounded = pmax(S_obs, S_min)   # S bounded below, for denominators

  # truncation distribution at the observed treatment; G_bounded is bounded below
  # for denominators, while the jumps dG use the unbounded G
  G_bounded = pmax(nuisance$G, G_min)
  dG = nuisance$G - cbind(0, nuisance$G[, -m, drop = F])

  # Building blocks of m1 and m2, with S and G at the observed treatment:
  #   g(v)  = dG(v)/{S(v) G(v)^2}, the integrand of the truncation terms;
  #   C(x)  = sum_{v < x} g(v) and CF(x) = sum_{v < x} F(v) g(v), F = 1 - S;
  #   SG_Q  = S(Q) G(Q), the denominator of the boundary term at v = Q.
  # C and CF are n x m matrices on the grid; a sum over v in [lo, hi) is then
  # C(hi) - C(lo), so m1 and m2 need two lookups per subject instead of a loop.
  # cbind(0, cumsum[, -m]) shifts the cumulative sums right by one column, turning
  # sum_{v <= t_k} into the strict sum_{v < t_k} while keeping m columns.
  integrand = dG/(S_obs_bounded*G_bounded^2)
  C = cbind(0, row_cumsum(integrand)[, -m, drop = F])
  CF = cbind(0, row_cumsum((1 - S_obs)*integrand)[, -m, drop = F])
  SG_Q = at_index(S_obs_bounded, index_Q)*at_index(G_bounded, index_Q)

  # m1(Q, X1, A, Z, t) = 1(Q >= t)/{S(Q) G(Q)} - sum_{v in [max(t, Q), X1)} g(v),
  # an n x kmax matrix (it depends on t), written by the position of t relative to
  # (Q, X1)
  C_Q = at_index(C, index_Q)
  C_X1 = at_index(C, index_X1)
  m1 = ifelse(index_matrix <= index_Q, 1/SG_Q - (C_X1 - C_Q),           # t <= Q
       ifelse(index_matrix < index_X1, -(C_X1 - C[, k_seq, drop = F]),  # Q < t < X1
              0))                                                       # t >= X1
  # m2(Q, X1, A, Z) = F(Q)/{S(Q) G(Q)} - sum_{v in [Q, X1)} F(v) g(v), a vector of
  # length n (it does not depend on t)
  m2 = (1 - at_index(S_obs, index_Q))/SG_Q -
    (at_index(CF, index_X1) - at_index(CF, index_Q))
  # without the augmentation for truncation, m1 and m2 are dropped (and V3 below)
  if (!trunc_aug) {
    m1[] = 0
    m2[] = 0
  }

  # treatment weights 1(A = a)/pi_a(Z)
  pi_a = if (a == 1) nuisance$PS else 1 - nuisance$PS
  IPTW_a = (data$A == a)/pi_a
  Delta = data$Delta
  G_X1 = at_index(G_bounded, index_X1)
  # the factor multiplying 1 - IPTW_a in W and W3
  invG_plus_m2 = 1/G_X1 + m2

  ## Lambda1 and Lambda2
  Y1 = (index_Q < index_matrix) & (index_X1 >= index_matrix)
  at_X1 = index_X1 == index_matrix
  dN1 = data$delta1*at_X1
  dN2 = (1 - data$delta1)*data$delta2*at_X1
  omega = IPTW_a*Delta/(G_bounded[, k_seq, drop = F]*nuisance$S_D_X1)
  W = Delta/nuisance$S_D_X1*(IPTW_a*m1 + (1 - IPTW_a)*invG_plus_m2)
  # S(t- | a, Z) on the grid: cbind(1, S_a[, -m]) shifts S right by one column (S = 1
  # before the first grid point), and [, k_seq] keeps the kmax target columns.
  # The left limit is used because E{Y_1(t) | a, Z} = P(T >= t | a, Z) = S(t- | a, Z)
  # and E{dN_1(t) | a, Z} = S(t- | a, Z) dLambda_1(t | a, Z). For continuous T, using
  # S(t) instead does not matter much, but with ties it would bias it.
  S_minus = cbind(1, S_a[, -m, drop = F])[, k_seq, drop = F]
  dLambda1 = row_jump(nuisance$Lambda1[[a + 1]])
  dLambda2 = row_jump(nuisance$Lambda2[[a + 1]])

  num1_IPW = colSums(weights*omega*dN1)
  num2_IPW = colSums(weights*omega*dN2)
  den_IPW = colSums(weights*omega*Y1)
  num1_AIPW = num1_IPW + colSums(weights*W*S_minus*dLambda1[, k_seq, drop = F])
  num2_AIPW = num2_IPW + colSums(weights*W*S_minus*dLambda2[, k_seq, drop = F])
  den_AIPW = den_IPW + colSums(weights*W*S_minus)

  ## Lambda3: dLambda3(t) is computed only at the time points k3 where its numerator
  ## can be nonzero, the union of
  ##   * the observed Lambda3 event times, i.e., X2 of the subjects with
  ##     delta1 = delta2 = 1 and X1 < X2 (a terminal event after an observed
  ##     non-terminal event), where dN3 jumps, and
  ##   * the jump times of the baseline B3, which rho and m4 carry;
  ## elsewhere dLambda3(t) is 0. All subjects enter the sums at k3.
  # N3(t) = 1(T1 < T2 <= t): a tie X1 = X2 with delta1 = delta2 = 1 is a non-terminal
  # event with no time at risk of the terminal event, so it is not a Lambda3 event
  is_event3 = data$delta1 == 1 & data$delta2 == 1 & data$X1 < data$X2
  # k3: integer vector of the sorted grid indices of these time points, up to kmax;
  # it selects the Lambda3 target columns (e.g., m1[, k3]), and the jumps are filled
  # into the length-kmax vectors below at these positions, with 0 elsewhere
  # jumps of the baseline cumulative hazard B3 of Lambda3 on the grid
  dB3 = row_jump(nuisance$B3)
  k3 = sort(unique(c(index_X2[is_event3], which(colSums(dB3 > 0) > 0))))
  k3 = k3[k3 <= kmax]
  dLambda3_IPW = dLambda3_AIPW = numeric(kmax)

  if (length(k3) > 0) {
    # the C++ routine uses 0-based grid indices
    aug3 = trunc_aug_cpp(S = S_a, dLambda1 = dLambda1, lp3 = nuisance$lp3[[a + 1]],
                        B3 = nuisance$B3, dB3 = dB3, G = nuisance$G, dG = dG,
                        index_Q = index_Q - 1L, index_X1 = index_X1 - 1L,
                        need_m = data$A == a & Delta == 1, k_target = k3 - 1L,
                        S_min = S_min, G_min = G_min)
    # n x length(k3) matrix whose (i, l) entry is the grid index k3[l]; 
    # all rows are the same
    index3_matrix = matrix(k3, n, length(k3), byrow = T)
    Y3 = data$delta1*((index_X1 < index3_matrix) & (index_X2 >= index3_matrix))
    dN3 = is_event3*(index_X2 == index3_matrix)
    Delta3 = Delta*(1 - (1 - data$delta2)*(index_X2 <= index3_matrix))
    omega3 = IPTW_a/(G_X1*nuisance$S_D_t[, k3, drop = F])
    S_D_X3tilde = nuisance$S_D_X3tilde[, k3, drop = F]
    V3 = IPTW_a*Delta3/S_D_X3tilde*trunc_aug
    W3 = Delta3/S_D_X3tilde*(IPTW_a*m1[, k3, drop = F] + (1 - IPTW_a)*invG_plus_m2)

    num3_IPW = colSums(weights*omega3*dN3)
    den3_IPW = colSums(weights*omega3*Y3)
    num3 = num3_IPW + colSums(weights*(W3*aug3$rho_diagonal + V3*aug3$m4))
    den3 = den3_IPW + colSums(weights*(W3*aug3$R_diagonal + V3*aug3$m3))
    dLambda3_IPW[k3] = num3_IPW/den3_IPW
    dLambda3_AIPW[k3] = num3/den3
  }

  ## naive Nelson-Aalen estimators with left-truncated risk sets
  weights_a = weights*(data$A == a)
  Y3_all = data$delta1*((index_X1 < index_matrix) & (index_X2 >= index_matrix))
  dN3_all = is_event3*(index_X2 == index_matrix)
  naive = cbind(dLambda1 = colSums(weights_a*dN1)/colSums(weights_a*Y1),
                dLambda2 = colSums(weights_a*dN2)/colSums(weights_a*Y1),
                dLambda3 = colSums(weights_a*dN3_all)/colSums(weights_a*Y3_all))

  # for each method, a kmax x 3 matrix of the jumps dLambda_j^a(t) at grid[1:kmax],
  # columns j = 1, 2, 3: AIPW is the AIPW-trunc estimator (numerators and
  # denominators with the augmentation terms; with trunc_aug = FALSE, only the
  # augmentation for treatment), IPW drops the augmentation terms,
  # and naive is the Nelson-Aalen estimator with left-truncated risk sets
  list(AIPW = cbind(dLambda1 = num1_AIPW/den_AIPW, dLambda2 = num2_AIPW/den_AIPW,
                    dLambda3 = dLambda3_AIPW),
       IPW = cbind(dLambda1 = num1_IPW/den_IPW, dLambda2 = num2_IPW/den_IPW,
                   dLambda3 = dLambda3_IPW),
       naive = naive)
}


#' Direct estimator of the bivariate CDF for one arm, without the Markov assumption
#'
#' Estimates `CDF^a(t1, t2) = P(T1^a <= t1, T1^a < T2^a <= t2)` by solving the
#' AIPW-trunc estimating equation with the full data estimating function
#' `U^f = 1(T1 <= t1, T1 < T2 <= t2) - theta` directly, instead of plugging the
#' estimated `Lambda_j^a` into a formula that holds under the marginal Markov
#' assumption (`CIF_from_dLambda()`). The nuisance is the conditional distribution of
#' `(T1, T2)` given `(A, Z)`, through
#'   `K(s | a, Z) = P(T1 <= s, T1 < T2 <= t2 | a, Z)
#'                = sum_{u <= s} S(u- | a, Z) dLambda1(u | a, Z) [1 - exp{-Lambda3(t2 | u, a, Z)}]`
#' for `s <= t1`, with the conditional `Lambda3(t | u, a, Z)` of the Cox model with `T1`
#' as a covariate, so neither the conditional nor the marginal Markov assumption is
#' used. See the Supplementary Material of the paper for the derivation.
#'
#' The estimating equation is linear in `theta`, with the solution
#' `sum_i w_i {I_i phi_i/G(X1_i) + I_i m5_i + (1 - I_i) k_i (1/G(X1_i) + m2_i)} /
#'  sum_i w_i {1/G(X1_i) + m2_i}`,
#' where `I = 1(A = a)/pi_a(Z)`, `phi = 1(T1 <= t1, T1 < T2 <= t2)`, `k = K(t1 | a, Z)`,
#' `w = Delta_c/S_D(X_c - Q | A)` is the inverse probability of censoring weight for
#' observing `phi` and `T` (`Delta_c` = 1 if they are observed, `X_c = min(X2, t2)` if
#' `T1 <= t1` is observed, and `X1` otherwise), `m2` is as in `dLambda_trunc()` and
#'   `m5 = K(min(Q, t1))/{S(Q) G(Q)} - sum_{v in [Q, X1)} K(min(v, t1)) g(v)`,
#' `g(v) = dG(v)/{S(v) G(v)^2}`. The IPW estimator drops the augmentation terms:
#' `sum_i w_i I_i phi_i/G(X1_i) / sum_i w_i I_i/G(X1_i)`.
#'
#' For `t1 > t2`, `CDF(t1, t2) = CDF(t2, t2)`, so `t1` is replaced by `min(t1, t2)`.
#'
#' @param data,grid,nuisance,a,weights,S_min,G_min,trunc_aug As in `dLambda_trunc()`;
#'   `nuisance` must contain `S_D_X3tilde_t2` at `time_interest` (see
#'   `nuisance_trunc()` with `time_S_D = time_interest`).
#' @param time_interest Numeric vector of time points `t2`, sorted.
#' @param time1_interest Numeric vector of time points `t1`.
#' @return A list with elements `AIPW` and `IPW`, each a list with one element per
#'   `t1` in `time1_interest`, a numeric vector of the estimates at `t2` in
#'   `time_interest`. The estimates are raw: they may lie outside `[0, 1]`.
#' @noRd
CDF_direct_trunc = function(data, grid, nuisance, a, time_interest, time1_interest,
                             weights, S_min, G_min, trunc_aug = TRUE){
  n = nrow(data)
  m = length(grid)
  if (is.null(nuisance$S_D_X3tilde_t2) ||
      !identical(dim(nuisance$S_D_X3tilde_t2), c(n, length(time_interest)))) {
    stop('nuisance should contain S_D_X3tilde_t2 at time_interest!')
  }
  index_Q = match(data$Q, grid)
  index_X1 = match(data$X1, grid)
  at_index = function(M, j) M[cbind(1:n, j)]

  # S(t | A, Z) at the observed treatment and S(t | a, Z) for the arm of interest, as
  # in dLambda_trunc()
  S_arm = map(1:2, ~exp(-nuisance$Lambda1[[.x]] - nuisance$Lambda2[[.x]]))
  S_obs = S_arm[[1]]
  S_obs[data$A == 1, ] = S_arm[[2]][data$A == 1, ]
  S_obs_bounded = pmax(S_obs, S_min)
  S_minus_a = cbind(1, S_arm[[a + 1]][, -m, drop = F])
  dLambda1_a = row_jump(nuisance$Lambda1[[a + 1]])
  exp_lp3_a = exp(nuisance$lp3[[a + 1]])

  # truncation terms: g(v) = dG(v)/{S(v) G(v)^2}, restricted to v in [Q, X1), so
  # that sum_{v in [Q, X1)} H(v) g(v) = rowSums(H*g_QX1) for an n x m matrix H
  G_bounded = pmax(nuisance$G, G_min)
  dG = nuisance$G - cbind(0, nuisance$G[, -m, drop = F])
  index_matrix = matrix(1:m, n, m, byrow = T)
  g_QX1 = dG/(S_obs_bounded*G_bounded^2)*((index_matrix >= index_Q) & (index_matrix < index_X1))
  SG_Q = at_index(S_obs_bounded, index_Q)*at_index(G_bounded, index_Q)
  # m2(Q, X1, A, Z) = F(Q)/{S(Q) G(Q)} - sum_{v in [Q, X1)} F(v) g(v), as in dLambda_trunc()
  m2 = (1 - at_index(S_obs, index_Q))/SG_Q - rowSums((1 - S_obs)*g_QX1)
  if (!trunc_aug) m2[] = 0
  G_X1 = at_index(G_bounded, index_X1)
  invG_plus_m2 = 1/G_X1 + m2

  pi_a = if (a == 1) nuisance$PS else 1 - nuisance$PS
  IPTW_a = (data$A == a)/pi_a

  est = map(time1_interest, function(t1_in){
    out = map(seq_along(time_interest), function(l){
      t2 = time_interest[l]
      t1 = min(t1_in, t2)
      k1 = findInterval(t1, grid)   # grid points u <= t1
      k2 = findInterval(t2, grid)   # B3(t2) = B3 at the last grid point <= t2

      # K(s | a, Z) on the grid: b(u) = S(u-) dLambda1(u) [1 - exp{-Lambda3(t2 | u)}]
      # for u <= t1, with Lambda3(t2 | u) = {B3(t2) - B3(u)} exp{lp3(u)}, cumulated
      # over u and constant after t1
      if (k1 == 0) {
        K = matrix(0, n, m)
      } else {
        B3_t2 = if (k2 == 0) 0 else nuisance$B3[, k2]
        Lambda3_t2 = pmax(B3_t2 - nuisance$B3[, 1:k1, drop = F], 0)*exp_lp3_a[, 1:k1, drop = F]
        b = S_minus_a[, 1:k1, drop = F]*dLambda1_a[, 1:k1, drop = F]*(1 - exp(-Lambda3_t2))
        K_k1 = row_cumsum(b)
        K = cbind(K_k1, matrix(K_k1[, k1], n, m - k1))
      }
      k_t1 = K[, max(k1, 1)]*(k1 > 0)   # K(t1 | a, Z)
      # m5 = K(min(Q, t1))/{S(Q) G(Q)} - sum_{v in [Q, X1)} K(min(v, t1)) g(v)
      m5 = if (trunc_aug) at_index(K, index_Q)/SG_Q - rowSums(K*g_QX1) else rep(0, n)

      # phi = 1(T1 <= t1, T1 < T2 <= t2) and its observation: phi needs follow-up until
      # min(T2, t2) if T1 <= t1 is observed, and only until T otherwise
      early_T1 = data$delta1 == 1 & data$X1 <= t1
      phi = early_T1*data$delta2*(data$X2 <= t2)*(data$X1 < data$X2)
      Delta_c = data$Delta*(1 - early_T1*(1 - data$delta2)*(data$X2 <= t2))
      S_D_c = ifelse(early_T1, nuisance$S_D_X3tilde_t2[, l], nuisance$S_D_X1)
      w = weights*Delta_c/S_D_c

      num_IPW = sum(w*IPTW_a*phi/G_X1)
      den_IPW = sum(w*IPTW_a/G_X1)
      num = sum(w*(IPTW_a*phi/G_X1 + IPTW_a*m5 + (1 - IPTW_a)*k_t1*invG_plus_m2))
      den = sum(w*invG_plus_m2)
      c(AIPW = num/den, IPW = num_IPW/den_IPW)
    })
    list(AIPW = map_dbl(out, 'AIPW'), IPW = map_dbl(out, 'IPW'))
  })
  list(AIPW = map(est, 'AIPW'), IPW = map(est, 'IPW'))
}


#' CIFs from the jumps of the cumulative transition rates
#'
#' Computes the CIFs of both arms under the Markov assumption, with
#' `S(u) = exp{-Lambda_1(u) - Lambda_2(u)}`,
#' `CIF_j(t) = sum_{u <= t} S(u-) dLambda_j(u)` for `j = 1, 2`,
#' the bivariate CDF
#' `CDF(t1, t2) = P(T_1 <= t1, T_1 < T_2 <= t2)
#'   = sum_{u <= min(t1, t2)} S(u-) dLambda_1(u) [1 - exp{Lambda_3(u) - Lambda_3(t2)}]`,
#' with `t1` in `time1_interest` and `t2` in `time_interest` (for `t1 > t2`, it equals
#' `CDF(t2, t2)`), and the conditional CIF
#' `CIF_3_conditional(t | t1) = 1 - exp{Lambda_3(t1) - Lambda_3(t)}` for `t > t1` and 0
#' otherwise. NA or negative jumps are set to 0, and the CIFs are capped at
#' `1 - CIF_epsilon`.
#'
#' @param dLambda_ls List of length 2 over `a = 0, 1` of numeric matrices of jumps, each
#'   with one row per time point in `grid_k` and 3 columns (`Lambda1`, `Lambda2`,
#'   `Lambda3`), e.g., one method of the output of `dLambda_trunc()` for each arm.
#' @param grid_k Numeric vector, sorted, the time points of the rows of the matrices
#'   in `dLambda_ls`.
#' @param time_interest Numeric vector of time points, sorted, at which to evaluate
#'   the CIFs (`t2` for `CDF`).
#' @param time1_interest Numeric vector of non-terminal event times, `t1` in `CDF` and
#'   the conditioning times in `CIF3_conditional`, or `NULL` if neither is requested.
#' @param estimand Character vector, one or more of `'all'`, `'CIF1'`, `'CIF2'`,
#'   `'CDF'`, `'CIF3_conditional'`; `'all'` stands for `'CIF1'`, `'CIF2'` and
#'   `'CDF'`.
#' @param add_contrast Logical scalar; if `TRUE`, also computes risk differences and
#'   ratios.
#' @param CIF_epsilon Numeric scalar in `[0, 1)`; the CIFs are capped at
#'   `1 - CIF_epsilon`, see `causalAIPWtrunc()`.
#' @param CDF_direct List of the direct estimates of the bivariate CDF, which are not
#'   functions of the jumps and are passed through to `assemble_CIF()`; of length 0
#'   if `CDF_direct` is not requested.
#' @return A data frame as described in `assemble_CIF()`.
#' @noRd
CIF_from_dLambda = function(dLambda_ls, grid_k, time_interest, time1_interest,
                            estimand, add_contrast, CIF_epsilon = 1e-6,
                            CDF_direct = list()){
  estimand = expand_estimand(estimand)
  pos = findInterval(time_interest, grid_k)
  value_at = function(x, p) c(0, x)[p + 1]

  # arm_est: list over a = 0, 1, each a list with, on grid_k, the cumulative
  # transition rates Lambda (a matrix with columns Lambda1, Lambda2, Lambda3), the
  # jumps dCIF1 = S(u-) dLambda1(u) of CIF1, and the CIFs CIF1 and CIF2 (vectors);
  # CDF and CIF3_conditional are computed from dCIF1 and Lambda[, 3] below
  arm_est = map(dLambda_ls, function(dLambda_a){
    # negative or undefined jumps (e.g., 0/0 beyond the last event) are set to 0
    dLambda_a[is.na(dLambda_a) | dLambda_a < 0] = 0
    Lambda_a = apply(dLambda_a, 2, cumsum)
    if (!is.matrix(Lambda_a)) Lambda_a = matrix(Lambda_a, nrow = 1)
    S = exp(-Lambda_a[, 1] - Lambda_a[, 2])
    S_minus = c(1, S[-length(S)])
    dCIF1 = S_minus*dLambda_a[, 1]
    list(Lambda = Lambda_a,
         dCIF1 = dCIF1,
         CIF1 = cumsum(dCIF1),
         CIF2 = cumsum(S_minus*dLambda_a[, 2]))
  })

  # CIF1 and CIF2 can exceed 1 when the estimated jumps are large, since a jump dLambda
  # adds S(u-) dLambda to the CIFs while S drops by only S(u-) {1 - exp(-dLambda)}.
  # They are capped below 1 so that the log-log transformation of transform_est() is
  # defined; CDF and CIF3_conditional are capped as well, CDF for the same reason
  # (it is at most CIF1) and CIF3_conditional for an infinite Lambda3(t) - Lambda3(t1).
  cap = function(x) pmin(x, 1 - CIF_epsilon)

  # evaluate the step functions CIF1 and CIF2 on grid_k at time_interest:
  # CIF1[[a + 1]] is CIF1^a(time_interest), and similarly for CIF2
  CIF1 = map(arm_est, ~cap(value_at(.x$CIF1, pos)))
  CIF2 = map(arm_est, ~cap(value_at(.x$CIF2, pos)))
  # bivariate CDF^a(t1, t2) = sum_{u <= min(t1, t2)} dCIF1(u) [1 - exp{Lambda3(u) -
  # Lambda3(t2)}], one element per t1 in time1_interest, each a list over a = 0, 1 of
  # the values at t2 in time_interest
  CDF = if ('CDF' %in% estimand) map(time1_interest, function(t1){
    map(arm_est, function(x){
      Lambda3 = x$Lambda[, 3]
      cap(map_dbl(seq_along(time_interest), function(i){
        k1 = findInterval(min(t1, time_interest[i]), grid_k)
        if (k1 == 0) return(0)
        sum(x$dCIF1[1:k1]*(1 - exp(Lambda3[1:k1] - value_at(Lambda3, pos[i]))))
      }))
    })
  }) else list()
  # conditional CIF3_conditional^a(t | t1) = 1 - exp{Lambda3(t1) - Lambda3(t)}, t > t1
  CIF3_conditional = if ('CIF3_conditional' %in% estimand) map(time1_interest, function(t1){
    pos1 = findInterval(t1, grid_k)
    map(arm_est, function(x){
      Lambda3 = x$Lambda[, 3]
      cap(ifelse(time_interest <= t1, 0, 1 - exp(value_at(Lambda3, pos1) - value_at(Lambda3, pos))))
    })
  }) else list()
  assemble_CIF(time_interest, estimand, add_contrast, CIF1, CIF2, CDF, CIF3_conditional,
               CDF_direct)
}


#' Expand and check the requested estimands
#'
#' `'all'` stands for `'CIF1'`, `'CIF2'` and `'CDF'`; `'CIF3_conditional'` and
#' `'CDF_direct'` are computed only when requested explicitly.
#'
#' @param estimand Character vector, one or more of `'all'`, `'CIF1'`, `'CIF2'`,
#'   `'CDF'`, `'CIF3_conditional'`, `'CDF_direct'`.
#' @return Character vector of the requested estimands without `'all'`.
#' @noRd
expand_estimand = function(estimand){
  choices = c('all', 'CIF1', 'CIF2', 'CDF', 'CIF3_conditional', 'CDF_direct')
  if (any(!estimand %in% choices)) {
    stop('The estimand should be one or some of the following: ',
         paste(choices, collapse = ', '))
  }
  if (any(estimand == 'all')) estimand = union(c('CIF1', 'CIF2', 'CDF'), setdiff(estimand, 'all'))
  estimand
}


#' Check the estimand of an exported function
#'
#' The exported `causalAIPWtrunc()` and `full_data_est_trunc()` accept the estimands
#' below; the direct estimator of the bivariate CDF (`'CDF_direct'`) is under
#' development and only available through the internal `causalAIPWtrunc_dev()` and
#' `full_data_est_trunc_dev()`.
#' @noRd
check_public_estimand = function(estimand){
  choices = c('all', 'CIF1', 'CIF2', 'CDF', 'CIF3_conditional')
  if (any(!estimand %in% choices)) {
    stop('The estimand should be one or some of the following: ',
         paste(choices, collapse = ', '))
  }
  invisible(estimand)
}


#' Arrange the CIF estimates of both arms into a data frame
#'
#' Shared by `CIF_from_dLambda()` and `full_data_est_trunc()`, so that the estimators
#' and the full data benchmark have the same columns.
#'
#' @param time_interest Numeric vector of time points at which the CIFs are
#'   evaluated.
#' @param estimand Character vector, one or more of `'all'`, `'CIF1'`, `'CIF2'`,
#'   `'CDF'`, `'CIF3_conditional'`.
#' @param add_contrast Logical scalar; if `TRUE`, also reports risk differences and
#'   ratios.
#' @param CIF1 List of length 2 over `a = 0, 1` of numeric vectors with one value
#'   per time point in `time_interest`, the estimates of `CIF1^a`.
#' @param CIF2 List of length 2 over `a = 0, 1` as in `CIF1`, the estimates of
#'   `CIF2^a`.
#' @param CDF List of length `length(time1_interest)`, with one element per time
#'   point `t1` in `time1_interest`, each a list of length 2 over `a = 0, 1` as in
#'   `CIF1`, the estimates of the joint `CDF^a(t1, t2)` at `t2` in `time_interest`;
#'   of length 0 if `CDF` is not requested.
#' @param CIF3_conditional List as in `CDF`, the estimates of the conditional
#'   `CIF3_conditional^a(t | t1)`; of length 0 if `CIF3_conditional` is not requested.
#' @param CDF_direct List as in `CDF`, the direct estimates of the joint
#'   `CDF^a(t1, t2)` without the Markov assumption (`CDF_direct_trunc()`); of length
#'   0 if `CDF_direct` is not requested.
#' @return A data frame with one row per time point in `time_interest` and columns
#'   `time` and `est_<name>_0`, `est_<name>_1` (and `est_<name>_diff`,
#'   `est_<name>_ratio` if `add_contrast = TRUE`) for each `name` in `estimand`,
#'   where the `CDF`, `CIF3_conditional` and `CDF_direct` columns have the suffix
#'   `.T1.l` for the `l`-th time point in `time1_interest` if there are several.
#' @noRd
assemble_CIF = function(time_interest, estimand, add_contrast, CIF1, CIF2, CDF,
                        CIF3_conditional = list(), CDF_direct = list()){
  estimand = expand_estimand(estimand)
  out = data.frame(time = time_interest)
  # add the columns est_<name>_0 and est_<name>_1 (and est_<name>_diff and
  # est_<name>_ratio), each followed by suffix, from est_by_arm, a list over
  # a = 0, 1 of the estimates at time_interest
  add_est = function(out, name, est_by_arm, suffix = ''){
    col_name = function(type) paste0('est_', name, '_', type, suffix)
    est0 = est_by_arm[[1]]
    est1 = est_by_arm[[2]]
    out[[col_name(0)]] = est0
    out[[col_name(1)]] = est1
    if (add_contrast) {
      out[[col_name('diff')]] = est1 - est0
      out[[col_name('ratio')]] = est1/est0
    }
    out
  }
  if ('CIF1' %in% estimand) out = add_est(out, 'CIF1', CIF1)
  if ('CIF2' %in% estimand) out = add_est(out, 'CIF2', CIF2)
  # one set of CDF (or CIF3_conditional) columns per time point t1, with the suffix
  # .T1.l for the l-th one if there are several
  add_by_t1 = function(out, name, est_by_t1){
    for (l in seq_along(est_by_t1)){
      suffix = if (length(est_by_t1) == 1) '' else paste0('.T1.', l)
      out = add_est(out, name, est_by_t1[[l]], suffix)
    }
    out
  }
  if ('CDF' %in% estimand) out = add_by_t1(out, 'CDF', CDF)
  if ('CIF3_conditional' %in% estimand) {
    out = add_by_t1(out, 'CIF3_conditional', CIF3_conditional)
  }
  if ('CDF_direct' %in% estimand) out = add_by_t1(out, 'CDF_direct', CDF_direct)
  out
}


#' Full data estimator for left-truncated semi-competing risks
#'
#' \code{full_data_est_trunc()} computes the full data estimators of the treatment-specific
#' risks from the potential outcomes \eqn{(T_1^a, T_2^a)}, \eqn{a = 0, 1}, of all subjects
#' in the population before truncation and censoring. They are unattainable in practice
#' and serve as a benchmark in simulations, e.g., with the full data \code{dat_full}
#' returned by \code{\link{sim_data_trunc}}.
#'
#' With \eqn{N} subjects in the full data, the estimators are the empirical probabilities
#' \deqn{\widehat{\mathrm{CIF}}_1^a(t) = N^{-1}\sum_i 1(T_{1i}^a \le t), \quad
#'       \widehat{\mathrm{CIF}}_2^a(t) = N^{-1}\sum_i 1(T_{1i}^a = \infty, T_{2i}^a \le t).}
#' Under the marginal Markov assumption, the bivariate CDF
#' \eqn{\mathrm{CDF}^a(t_1, t_2) = P(T_1^a \le t_1, T_1^a < T_2^a \le t_2)} is estimated by
#' \deqn{\widehat{\mathrm{CDF}}{}^a(t_1, t_2) = N^{-1}\sum_i 1\{T_{1i}^a \le \min(t_1, t_2)\}
#'       [1 - \exp\{\hat\Lambda_3^a(T_{1i}^a) - \hat\Lambda_3^a(t_2)\}],}
#' and the conditional CIF by
#' \eqn{\widehat{\mathrm{CIF}}_{3,\mathrm{conditional}}^a(t \mid t_1) = 1 - \exp\{\hat\Lambda_3^a(t_1) - \hat\Lambda_3^a(t)\}}
#' for \eqn{t > t_1} (and 0 otherwise), where \eqn{\hat\Lambda_3^a} is the Nelson-Aalen
#' estimator with at-risk indicator \eqn{1(T_1^a < u \le T_2^a)}, i.e., the solution of the
#' full data estimating equation for \eqn{\Lambda_3^a}. These are the same functionals of
#' \eqn{(\mathrm{CIF}_1^a, \Lambda_3^a)} as in \code{\link{causalAIPWtrunc}}.
#'
#' @param data A data.frame with the potential outcomes, one row per subject in the full
#'   data. The non-terminal event time is \code{Inf} if the terminal event occurs first.
#' @param T1_0 Character scalar giving the column name of the potential non-terminal
#'   event time under \eqn{a = 0}.
#' @param T2_0 Character scalar giving the column name of the potential terminal event
#'   time under \eqn{a = 0}.
#' @param T1_1 Character scalar giving the column name of the potential non-terminal
#'   event time under \eqn{a = 1}.
#' @param T2_1 Character scalar giving the column name of the potential terminal event
#'   time under \eqn{a = 1}.
#' @param estimand Character vector, one or more of \code{"all"}, \code{"CIF1"},
#'   \code{"CIF2"}, \code{"CDF"}, \code{"CIF3_conditional"};
#'   \code{"all"} stands for \code{"CIF1"}, \code{"CIF2"} and \code{"CDF"}.
#' @param time_interest Numeric vector of time points at which to evaluate the
#'   estimands (\eqn{t_2} for \code{"CDF"}); nonpositive values are dropped.
#' @param time1_interest Numeric vector of non-terminal event times, \eqn{t_1} for
#'   \code{"CDF"} and the conditioning times for \code{"CIF3_conditional"}. Required
#'   for both.
#' @param add_contrast Logical scalar; if \code{TRUE}, also reports risk differences
#'   and ratios.
#' @param name Optional character scalar, the method label; if given, it is added as
#'   the first column \code{method}, so that the output can be combined with the
#'   \code{est} component of \code{\link{causalAIPWtrunc}}.
#'
#' @return A data frame with the same columns as the \code{est} component of
#'   \code{\link{causalAIPWtrunc}}: \code{time} and \code{est_CIF*}, and \code{method} if
#'   \code{name} is given.
#'
#' @examples
#' sim = sim_data_trunc(n = 300)
#' full_data_est_trunc(sim$dat_full, time_interest = c(2, 3, 4),
#'                     time1_interest = 1.5)
#' @export
full_data_est_trunc = function(data, T1_0 = 'T1_0', T2_0 = 'T2_0',
                               T1_1 = 'T1_1', T2_1 = 'T2_1',
                               estimand = 'all', time_interest,
                               time1_interest = NULL,
                               add_contrast = F, name = NULL){
  check_public_estimand(estimand)
  full_data_est_trunc_dev(data, T1_0 = T1_0, T2_0 = T2_0, T1_1 = T1_1, T2_1 = T2_1,
                          estimand = estimand, time_interest = time_interest,
                          time1_interest = time1_interest, add_contrast = add_contrast,
                          name = name)
}


#' Development version of full_data_est_trunc()
#'
#' Same as the exported `full_data_est_trunc()`, with the same arguments, and also
#' accepts `estimand = 'CDF_direct'`, which is under development: the full data version
#' of the direct estimator of the bivariate CDF without the Markov assumption, the
#' empirical probability `N^{-1} sum_i 1(T1_i^a <= min(t1, t2), T1_i^a < T2_i^a <= t2)`.
#' @noRd
full_data_est_trunc_dev = function(data, T1_0 = 'T1_0', T2_0 = 'T2_0',
                                   T1_1 = 'T1_1', T2_1 = 'T2_1',
                                   estimand = 'all', time_interest,
                                   time1_interest = NULL,
                                   add_contrast = F, name = NULL){
  if (!is.data.frame(data)) stop('Input dataset should be a dataframe!')
  vars = c(T1_0, T2_0, T1_1, T2_1)
  if (any(!vars %in% names(data))) {
    stop('Columns not found in data: ', paste(setdiff(vars, names(data)), collapse = ', '))
  }
  estimand = expand_estimand(estimand)
  need_t1 = any(c('CDF', 'CIF3_conditional', 'CDF_direct') %in% estimand)
  if (is.null(time1_interest) && need_t1) {
    stop('Please specify time to non-terminal event (time1_interest) for CDF!')
  }
  time_interest = sort(time_interest[time_interest > 0])
  if (length(time_interest) == 0) stop('time_interest should contain positive time points!')
  time1_interest = if (need_t1) sort(time1_interest) else NULL
  N = nrow(data)

  arm_est = map(list(vars[1:2], vars[3:4]), function(v){
    T1 = data[[v[1]]]
    T2 = data[[v[2]]]
    has_T1 = is.finite(T1)
    if (anyNA(c(T1, T2)) || any(T1[has_T1] > T2[has_T1])) {
      stop('Potential outcomes should be non-missing with T1 <= T2 (T1 = Inf without the non-terminal event)!')
    }
    # Nelson-Aalen for Lambda3 with risk set T1 < time3 <= T2
    in_risk3 = has_T1 & T2 > T1
    event_T2 = sort(T2[in_risk3])
    time3 = unique(event_T2)
    n_event3 = tabulate(match(event_T2, time3), nbins = length(time3))
    # #{T1 < s <= T2} = #{T1 < s} - #{T2 < s} at s = time3, as T1 < T2;
    # left.open = T makes findInterval() count the values strictly below s
    at_risk = findInterval(time3, sort(T1[in_risk3]), left.open = T) -
      findInterval(time3, event_T2, left.open = T)
    Lambda3 = c(0, cumsum(n_event3/at_risk))
    list(CIF1 = map_dbl(time_interest, ~mean(has_T1 & T1 <= .x)),
         CIF2 = map_dbl(time_interest, ~mean(!has_T1 & T2 <= .x)),
         T1 = T1[has_T1],
         T2_T1 = T2[has_T1],
         Lambda3 = function(x) Lambda3[findInterval(x, time3) + 1])
  })

  CIF1 = map(arm_est, ~.x$CIF1)
  CIF2 = map(arm_est, ~.x$CIF2)
  # bivariate CDF: the empirical CIF1 puts mass 1/N at each finite T1, so
  # CDF^a(t1, t2) = N^{-1} sum_{T1 <= min(t1, t2)} [1 - exp{Lambda3(T1) - Lambda3(t2)}]
  CDF = if ('CDF' %in% estimand) map(time1_interest, function(t1){
    map(arm_est, function(x){
      map_dbl(time_interest, function(t2){
        u = x$T1[x$T1 <= min(t1, t2)]
        sum(1 - exp(x$Lambda3(u) - x$Lambda3(t2)))/N
      })
    })
  }) else list()
  CIF3_conditional = if ('CIF3_conditional' %in% estimand) map(time1_interest, function(t1){
    map(arm_est, ~ifelse(time_interest <= t1, 0, 1 - exp(.x$Lambda3(t1) - .x$Lambda3(time_interest))))
  }) else list()
  # bivariate CDF without the Markov assumption: the empirical probability
  # N^{-1} sum_i 1{T1 <= min(t1, t2), T1 < T2 <= t2}
  CDF_direct = if ('CDF_direct' %in% estimand) map(time1_interest, function(t1){
    map(arm_est, function(x){
      map_dbl(time_interest, ~sum(x$T1 <= min(t1, .x) & x$T2_T1 > x$T1 & x$T2_T1 <= .x)/N)
    })
  }) else list()
  out = assemble_CIF(time_interest, estimand, add_contrast, CIF1, CIF2, CDF,
                     CIF3_conditional, CDF_direct)
  if (!is.null(name)) out = cbind(method = name, out)
  out
}


#' Sanity checks of the cleaned data before estimation
#'
#' Checks that there are no missing values, that `delta1`, `delta2` and `A` are 0/1,
#' that `0 <= Q < X1 <= X2` with `X1 = X2` when `delta1 = 0`, and that both treatment
#' arms are observed.
#'
#' Ties `X1 = X2` with `delta1 = delta2 = 1` are allowed: as `N_3(t) = 1(T1 < T2 <= t)`,
#' such a subject has a non-terminal event at `X1` and no `Lambda_3` event (see
#' `dLambda_trunc()`).
#'
#' @param data Data frame, cleaned data with columns `Q`, `X1`, `X2`, `delta1`,
#'   `delta2`, `A` and the covariates.
#' @return `NULL` invisibly; stops with an informative message if the data are
#'   invalid.
#' @noRd
check_trunc_data = function(data){
  if (anyNA(data)) stop('data contains NA in the variables used for estimation!')
  for (v in c('delta1', 'delta2', 'A')){
    if (any(!data[[v]] %in% c(0, 1))) stop(v, ' should be coded as 0/1!')
  }
  if (any(data$Q < 0)) stop('The truncation time Q should be nonnegative!')
  if (any(data$Q >= data$X1)) stop('Every subject must have Q < X1!')
  if (any(data$X1 > data$X2)) stop('Every subject must have X1 <= X2!')
  if (any(data$delta1 == 0 & data$X1 != data$X2)) {
    stop('X1 should equal X2 for subjects without the non-terminal event (delta1 = 0)!')
  }
  if (any(table(factor(data$A, levels = 0:1)) == 0)) stop('Both treatment arms should be observed!')
  invisible(NULL)
}


#' Point estimates from cleaned data
#'
#' Estimates the nuisance parameters, the jumps of `Lambda_j^a` on the grid and the
#' CIFs, for each requested method. Called by `causalAIPWtrunc()` on the data and on
#' each bootstrap sample.
#'
#' All arguments are as in `causalAIPWtrunc()`, after its argument checks and data
#' cleaning.
#'
#' @param data Data frame, cleaned data, with the columns `Delta` and `status` added.
#' @param Zs Character vector of covariate names in `data`, i.e., `Z1, ..., Zp`.
#' @param estimand Character vector, one or more of `'all'`, `'CIF1'`, `'CIF2'`,
#'   `'CDF'`, `'CIF3_conditional'`.
#' @param time_interest Numeric vector of positive time points, sorted, or `NULL` for
#'   all observed time points.
#' @param time1_interest Numeric vector of non-terminal event times, sorted, or `NULL`
#'   if neither `CDF` nor `CIF3_conditional` is requested.
#' @param PS_model Character scalar, `'logit'`, `'logit.quad'` or `'gbm'`.
#' @param trunc_model Character scalar, `'Cox'`, `'Cox.quad'`, `'pCox'`, `'pCox.int'`, `'pCox.int2'`, `'pCox.int3'` or `'KM'`.
#' @param time_model Character scalar, `'Cox'`, `'Cox.quad'`, `'pCox'`, `'pCox.int'`, `'pCox.int2'` or `'pCox.int3'`.
#' @param crossfit Logical scalar; if `TRUE`, the nuisance models are cross-fitted. The
#'   option `crossfit = 'auto'` of `causalAIPWtrunc()` is converted to a logical
#'   before this function is called: `TRUE` if any nuisance model is `'gbm'`, `'pCox'`,
#'   `'pCox.int'`, `'pCox.int2'` or `'pCox.int3'`, and `FALSE` otherwise.
#' @param k Integer scalar, the number of folds.
#' @param weights Nonnegative numeric vector of observation weights, one per row of
#'   `data`.
#' @param shuffle Logical scalar.
#' @param PS_min Numeric scalar in `[0, 0.5)`.
#' @param S_min Numeric scalar in `(0, 1)`.
#' @param G_min Numeric scalar in `(0, 1)`.
#' @param CIF_epsilon Numeric scalar in `[0, 1)`.
#' @param add_IPW Logical scalar.
#' @param add_naive_est Logical scalar.
#' @param trunc_aug Logical scalar, see `dLambda_trunc()`.
#' @param name Character vector of length 2, the labels of the AIPW-trunc and IPW
#'   methods.
#' @param add_trans Logical scalar; if `TRUE`, also returns the transformed estimates
#'   used for the bootstrap confidence intervals (see `transform_est()`).
#' @param silent Logical scalar.
#' @param add_contrast Logical scalar.
#' @return A list with
#'   * `est`: data frame as described in `assemble_CIF()`, with the additional first
#'     column `method` and one block of rows per method;
#'   * `dLambda`: named list over methods (named by the method labels) of data
#'     frames with one row per time point in `grid[1:kmax]` and columns `time` and
#'     `dLambda<j>_<a>`, the jump of `Lambda_j^a` at `time` for `j = 1, 2, 3` and
#'     `a = 0, 1`. The jumps are raw: they may be negative (AIPW) or `NaN` (0/0),
#'     which `CIF_from_dLambda()` sets to 0 before computing the CIFs;
#'   * `nuisance`: the nuisance estimates, see `nuisance_trunc()`;
#'   * `runtime`: a `difftime` object.
#' @noRd
causalAIPWtrunc_est = function(data, Zs, estimand, time_interest, time1_interest,
                               PS_model, trunc_model, time_model,
                               crossfit, k, weights, shuffle,
                               PS_min, S_min, G_min, CIF_epsilon,
                               add_IPW, add_naive_est, name,
                               add_trans, silent, add_contrast, trunc_aug = TRUE,
                               tuning = NULL){
  start_time = Sys.time()
  grid = sort(unique(c(data$Q, data$X1, data$X2)))
  if (is.null(time_interest)) time_interest = grid[grid > 0]
  # only time points up to the largest time point of interest are needed
  kmax = max(1, findInterval(max(c(time_interest, time1_interest)), grid))

  direct = 'CDF_direct' %in% expand_estimand(estimand)
  nuisance = nuisance_trunc(data, grid, weights, Zs, PS_model, trunc_model, time_model,
                        crossfit, k, shuffle, PS_min, S_min, G_min, silent, tuning,
                        time_S_D = if (direct) time_interest)
  if (!silent) message('Estimate nuisance parameters: completed in ',
                       format(nuisance$runtime))

  # list over a = 0, 1, each a list over the methods of kmax x 3 matrices of jumps
  dLambda_by_arm = map(0:1, ~dLambda_trunc(data, grid, nuisance, .x, kmax, weights,
                                           S_min, G_min, trunc_aug))
  methods = c('AIPW', if (add_IPW) 'IPW', if (add_naive_est) 'naive')
  labels = c(name[1], if (add_IPW) name[2], if (add_naive_est) 'naive')

  # direct estimates of the bivariate CDF without the Markov assumption: list over
  # a = 0, 1, each a list over the methods AIPW and IPW of lists over t1
  if (direct) {
    direct_by_arm = map(0:1, ~CDF_direct_trunc(data, grid, nuisance, .x, time_interest,
                                                time1_interest, weights, S_min, G_min,
                                                trunc_aug))
  }

  est = map2(methods, labels, function(method, label){
    dLambda_ls = map(dLambda_by_arm, ~.x[[method]])
    if (method == 'AIPW' && anyNA(unlist(dLambda_ls))) {
      warning('Method name: ', label, ', NA estimates of dLambda have occurred! Please check!')
    }
    # CDF_direct by t1 and arm, clipped to [0, 1 - CIF_epsilon] as the other CIFs
    # (for the log-log transformation); the naive method has no direct version
    CDF_direct = if (direct) map(seq_along(time1_interest), function(l){
      map(direct_by_arm, function(x){
        if (method == 'naive') return(rep(NA_real_, length(time_interest)))
        pmin(pmax(x[[method]][[l]], 0), 1 - CIF_epsilon)
      })
    }) else list()
    out = CIF_from_dLambda(dLambda_ls, grid[1:kmax], time_interest, time1_interest,
                           estimand, add_contrast, CIF_epsilon, CDF_direct)
    if (add_trans) out = transform_est(out)
    cbind(method = label, out)
  }) %>% bind_rows()

  dLambda = map(setNames(methods, labels), function(method){
    out = data.frame(time = grid[1:kmax])
    for (a in 0:1){
      dLambda_a = dLambda_by_arm[[a + 1]][[method]]
      for (j in 1:3) out[[paste0('dLambda', j, '_', a)]] = dLambda_a[, j]
    }
    out
  })

  list(est = est, dLambda = dLambda, nuisance = nuisance,
       runtime = round(Sys.time() - start_time, 2))
}


#' Causal estimation for left-truncated semi-competing risks via AIPW-trunc
#'
#' \code{causalAIPWtrunc()} estimates treatment-specific risks in semi-competing risks
#' data subject to covariate-dependent left truncation and right censoring. Subjects are
#' observed only if the truncation time \code{Q} is smaller than
#' \eqn{T = \min(T_1, T_2)}. The censoring time is \eqn{C = Q + D}, where the residual
#' censoring time \eqn{D} may depend on the treatment. The estimators augment inverse
#' probability of treatment, truncation and censoring weights, and are doubly robust with
#' respect to the two sets of nuisance models: (i) the cumulative transition rates of
#' \eqn{(T_1, T_2)} given \eqn{(A, Z)}, and (ii) the propensity score together with
#' the truncation distribution \eqn{G(t \mid A, Z) = P(Q \le t \mid A, Z)} and the
#' residual censoring distribution \eqn{S_D(t \mid A)}.
#'
#' The nuisance models are estimated separately so that one set does not rely on the
#' other, where "Cox" below refers to the Cox or penalized Cox model chosen by
#' \code{time_model} or \code{trunc_model}: \eqn{\Lambda_1} and \eqn{\Lambda_2} by Cox
#' models with left-truncated risk sets \eqn{(Q, X_1]}; \eqn{\Lambda_3(t \mid t_1, A, Z)}
#' by a Cox model among subjects with \code{delta1 = 1}, with entry time \code{X1}, exit
#' time \code{X2} and \eqn{T_1} as an additional covariate; \eqn{S_D} by Kaplan-Meier
#' within each treatment group; \eqn{G} by a Cox model on the reversed time scale with
#' inverse probability of censoring weights \eqn{\Delta / S_D(X_1 - Q \mid A)}, or, with
#' \code{trunc_model = "KM"}, by the product-limit estimator on the reversed time scale
#' with the same weights within each treatment group (Lynden-Bell's estimator for
#' right-truncated data, weighted for censoring); and the propensity score by regressing
#' \eqn{A} on \eqn{Z} (model \code{PS_model}) with weights
#' \eqn{\Delta / \{G(X_1 \mid A, Z) S_D(X_1 - Q \mid A)\}}, where \eqn{\Delta} indicates that
#' \eqn{T = \min(T_1, T_2)} is observed. With cross-fitting, all nuisance models of the
#' subjects in each fold are estimated from the other folds.
#'
#' Supported estimands are
#' \itemize{
#'   \item \code{"CIF1"}: risk of the non-terminal event,
#'   \item \code{"CIF2"}: risk of the terminal event without the non-terminal event,
#'   \item \code{"CDF"}: the bivariate CDF
#'         \eqn{\mathrm{CDF}^a(t_1, t_2) = P(T_1^a \le t_1, T_1^a < T_2^a \le t_2)}, the
#'         risk of the terminal event by \eqn{t_2} following the non-terminal event by
#'         \eqn{t_1}, with \eqn{t_1} in \code{time1_interest} and \eqn{t_2} in
#'         \code{time_interest} (for \eqn{t_1 > t_2} it equals
#'         \eqn{\mathrm{CDF}^a(t_2, t_2)}), under the marginal Markov assumption,
#'   \item \code{"CIF3_conditional"}: risk of the terminal event by \eqn{t} in
#'         \code{time_interest} given the non-terminal event at \code{time1_interest},
#'         under the marginal Markov assumption,
#'   \item \code{"all"}: \code{"CIF1"}, \code{"CIF2"} and \code{"CDF"}.
#' }
#'
#' @param data A data.frame containing the variables specified by \code{Q}, \code{X1},
#'   \code{X2}, \code{delta1}, \code{delta2}, \code{treatment} and \code{covars}.
#' @param Q Character scalar giving the column name of the left truncation time. Every
#'   subject must have \code{0 <= Q < X1}.
#' @param X1 Character scalar giving the column name of the observed time to the first
#'   event, \eqn{\min(T_1, T_2, C)}.
#' @param X2 Character scalar giving the column name of the observed time to the
#'   terminal event, \eqn{\min(T_2, C)}.
#' @param delta1 Character scalar giving the column name of the 0/1 indicator that the
#'   non-terminal event is observed at \code{X1}.
#' @param delta2 Character scalar giving the column name of the 0/1 indicator that the
#'   terminal event is observed at \code{X2}.
#' @param treatment Character scalar giving the column name of the 0/1 treatment.
#' @param covars Character vector of baseline covariate column names used in the
#'   nuisance models.
#' @param estimand Character vector, one or more of \code{"all"}, \code{"CIF1"},
#'   \code{"CIF2"}, \code{"CDF"}, \code{"CIF3_conditional"}.
#' @param time_interest Optional numeric vector of time points at which to evaluate the
#'   estimands (\eqn{t_2} for \code{"CDF"}); nonpositive values are dropped. If
#'   \code{NULL}, all unique observed time points are used.
#' @param time1_interest Numeric vector of non-terminal event times, \eqn{t_1} for
#'   \code{"CDF"} and the conditioning times for \code{"CIF3_conditional"}. Required
#'   for both.
#' @param PS_model Character scalar, the propensity score model: \code{"logit"}
#'   (weighted logistic regression), \code{"logit.quad"} (weighted logistic regression
#'   on the squared covariates, a misspecified model for simulations) or \code{"gbm"}
#'   (weighted gradient boosting).
#' @param trunc_model Character scalar, the model for the truncation distribution
#'   \eqn{G}: \code{"Cox"}, \code{"Cox.quad"} (Cox regression on the squared
#'   covariates, a misspecified model for simulations), \code{"pCox"} (L2-penalized
#'   Cox regression with natural spline basis functions of the continuous covariates,
#'   3 degrees of freedom each, the treatment unpenalized, tuned by
#'   cross-validation), \code{"pCox.int"} (as \code{"pCox"}, with the regressors of
#'   Wang et al. (2025): splines with 7 degrees of freedom, their squares and all
#'   pairwise products, under a single penalty), \code{"pCox.int2"} and
#'   \code{"pCox.int3"} (the regressors of \code{"pCox.int"} with splines with 5
#'   degrees of freedom, with the spline columns of the covariates unpenalized in
#'   \code{"pCox.int2"} and penalized 1000 times less than the other columns in
#'   \code{"pCox.int3"}, and the squares, the products and, for \eqn{\Lambda_3}, the
#'   spline columns of the non-terminal event time penalized; a \code{"pCox.int2"} fit
#'   that fails to converge is replaced by the \code{"pCox.int3"} fit, with a warning),
#'   \code{"pCox.int5"} (as \code{"pCox.int"}, with splines with 5 degrees of freedom,
#'   i.e., the regressors of \code{"pCox.int2"} under the single penalty of
#'   \code{"pCox.int"}: 76 regressors for \eqn{(A, Z_1, Z_2)} and 151 for
#'   \eqn{\Lambda_3}),
#'   \code{"pCox.lin7"} (as \code{"pCox"}, with splines with 7 degrees of freedom and
#'   the products of the variables themselves for each pair of variables, e.g.,
#'   \eqn{A Z_1}, \eqn{A Z_2}, \eqn{Z_1 Z_2}, under a single penalty),
#'   \code{"pCox.cross5"} (as \code{"pCox"}, with splines with 5 degrees of freedom
#'   and the products of the regressors of each pair of different variables, i.e.,
#'   pairwise tensor-product interactions of the spline bases, without squares,
#'   under a single penalty: 46 regressors for \eqn{(A, Z_1, Z_2)} and 106 for
#'   \eqn{\Lambda_3}),
#'   \code{"pCox.int5.def"} (the regressors and penalty of \code{"pCox.int5"}, with the
#'   penalty chosen by \code{cv.glmnet()} with its defaults: 10 folds, 100 values of
#'   lambda and the default \code{lambda.min.ratio}; the other penalized Cox models use
#'   5 folds and 20 values of lambda down to \code{1e-3} times the largest),
#'   \code{"pCox.cross5.def"} (the regressors and penalty of \code{"pCox.cross5"},
#'   with the penalty chosen as in \code{"pCox.int5.def"})
#'   or \code{"KM"} (the inverse probability of censoring weighted product-limit
#'   estimator on the reversed time scale within each treatment group, which ignores
#'   the covariates, i.e., assumes \eqn{G(t \mid A, Z) = G(t \mid A)}).
#' @param time_model Character scalar, the model for the cumulative transition rates:
#'   \code{"Cox"}, \code{"Cox.quad"}, \code{"pCox"}, \code{"pCox.int"},
#'   \code{"pCox.int2"}, \code{"pCox.int3"}, \code{"pCox.int5"}, \code{"pCox.lin7"} or
#'   \code{"pCox.cross5"}, \code{"pCox.int5.def"} or \code{"pCox.cross5.def"}, described under
#'   \code{trunc_model}. In
#'   \code{"Cox.quad"}, the non-terminal event time in the model for
#'   \eqn{\Lambda_3} enters linearly.
#' @param k Integer scalar, the number of folds for cross-fitting, between 2 and
#'   \code{nrow(data)}.
#' @param crossfit Logical scalar or \code{"auto"} (default). \code{"auto"} cross-fits
#'   all nuisance models when any of them is \code{"gbm"} or a penalized Cox model
#'   (\code{"pCox"}, \code{"pCox.int"}, \code{"pCox.int2"}, \code{"pCox.int3"},
#'   \code{"pCox.int5"}, \code{"pCox.lin7"}, \code{"pCox.cross5"},
#'   \code{"pCox.int5.def"} or \code{"pCox.cross5.def"}).
#' @param weights Optional nonnegative numeric vector of observation weights, one per
#'   row of \code{data}; if \code{NULL}, all weights are 1.
#' @param shuffle Logical scalar; if \code{TRUE}, rows are shuffled before forming
#'   folds.
#' @param PS_min Numeric scalar in \eqn{[0, 0.5)}, lower bound of the propensity score;
#'   scores are clipped to \code{[PS_min, 1 - PS_min]}.
#' @param S_min Numeric scalar in \eqn{(0, 1)}, lower bound for \eqn{S_D} and for
#'   \eqn{S(t \mid A, Z)} in denominators.
#' @param G_min Numeric scalar in \eqn{(0, 1)}, lower bound for \eqn{G(t \mid A, Z)} in
#'   denominators.
#' @param CIF_epsilon Numeric scalar in \eqn{[0, 1)}; the CIF estimates are capped at
#'   \code{1 - CIF_epsilon}. Without positivity, large estimated jumps of
#'   \eqn{\Lambda_1} or \eqn{\Lambda_2} can give estimates of \eqn{\mathrm{CIF}_1} or
#'   \eqn{\mathrm{CIF}_2} above 1; the cap keeps the estimates below 1, where the
#'   log-log transformation of the bootstrap confidence intervals is defined.
#' @param trunc_aug Logical scalar; if \code{TRUE} (default), the AIPW-trunc estimator
#'   augments both the treatment and the truncation weights. If \code{FALSE}, the
#'   augmentation for truncation is dropped: the estimator is AIPTW with inverse
#'   probability of truncation (and censoring) weights, which is doubly robust for
#'   confounding but requires a correct model for \eqn{G}. With
#'   \code{trunc_model = "KM"}, it adjusts for confounding while assuming that the
#'   truncation is independent of the covariates given the treatment.
#' @param add_IPW Logical scalar; if \code{TRUE}, also reports the IPW estimators.
#' @param add_naive_est Logical scalar; if \code{TRUE}, also reports the naive
#'   Nelson-Aalen estimators with left-truncated risk sets.
#' @param n_boot Integer scalar, the number of bootstrap replicates; \code{0} skips
#'   inference.
#' @param boot_raw Logical scalar; if \code{TRUE}, returns the raw bootstrap replicates.
#' @param boot_subject_folds Logical scalar; if \code{TRUE}, the folds within each
#'   bootstrap sample are formed by subject, so that the copies of a subject drawn
#'   more than once fall in the same fold: the cross-fitting folds and the
#'   cross-validation folds of the penalized Cox models (\code{"pCox"},
#'   \code{"pCox.int"}, ...). Otherwise (default) the folds are formed by row, and
#'   copies of a subject can be used both to fit and to evaluate a nuisance model.
#'   The cross-validation of \code{"gbm"} is formed by row in either case. The point
#'   estimate is not affected.
#' @param boot_freeze_tuning Logical scalar; if \code{TRUE}, the tuning parameters chosen
#'   by cross-validation on the original sample are reused in every bootstrap sample,
#'   without cross-validation: the penalty of each penalized Cox model (of \eqn{G},
#'   \eqn{\Lambda_1}, \eqn{\Lambda_2} and \eqn{\Lambda_3}, the geometric mean over the
#'   cross-fitting folds) and the number of trees of \code{"gbm"} (the median over
#'   the folds, rounded). Otherwise (default) they are chosen again in each bootstrap
#'   sample. The point estimate is not affected.
#' @param alpha Numeric scalar in \eqn{(0, 1)}, the significance level of the
#'   confidence intervals.
#' @param seed Optional integer scalar, the random seed.
#' @param name Optional character vector of length 1 or 2, the method label(s),
#'   defaulting to \code{"AIPWtrunc"} and \code{"IPW"}.
#' @param CI_raw Logical scalar; if \code{TRUE}, also returns Wald intervals on the
#'   original scale.
#' @param silent Logical scalar; if \code{TRUE}, suppresses progress messages.
#' @param add_contrast Logical scalar; if \code{TRUE}, also reports risk differences
#'   and ratios.
#' @param parallel Logical scalar; if \code{TRUE}, runs the bootstrap in parallel via
#'   \pkg{future.apply}.
#' @param n_cores Optional integer scalar, the number of workers when
#'   \code{parallel = TRUE}; if \code{NULL}, all detected cores are used.
#'
#' @return A list with components
#' \describe{
#'   \item{\code{est}}{Point estimates with columns \code{time} and \code{est_CIF*},
#'     and \code{method} if \code{add_IPW}, \code{add_naive_est} or \code{name} is
#'     given.}
#'   \item{\code{est_se}}{Bootstrap standard errors and confidence intervals in long format
#'     (or the raw replicates when \code{boot_raw = TRUE}); \code{NULL} if \code{n_boot = 0}.}
#'   \item{\code{dLambda}}{Jumps of the estimated cumulative transition rates on the
#'     observed time grid, up to the largest time point in \code{time_interest} and
#'     \code{time1_interest}, one data frame per method with columns \code{time} and
#'     \code{dLambda<j>_<a>}.}
#'   \item{\code{runtime}}{Runtime of the point estimation.}
#'   \item{\code{call}}{The matched call.}
#' }
#'
#' @examples
#' \dontrun{
#' dat = sim_data_trunc(n = 500)$dat
#' fit = causalAIPWtrunc(dat, covars = c('Z1', 'Z2'),
#'                       time_interest = c(2, 3, 4), time1_interest = 1.5,
#'                       add_IPW = TRUE, add_naive_est = TRUE, n_boot = 0)
#' fit$est
#' }
#' @export
causalAIPWtrunc = function(data, Q = 'Q', X1 = 'X1', X2 = 'X2',
                           delta1 = 'delta1', delta2 = 'delta2',
                           treatment = 'A', covars = 'Z',
                           estimand = 'all',
                           time_interest = NULL,
                           time1_interest = NULL,
                           PS_model = 'logit', trunc_model = 'Cox', time_model = 'Cox',
                           k = 5, crossfit = 'auto', weights = NULL, shuffle = T,
                           PS_min = 0.1, S_min = 0.05, G_min = 0.01,
                           CIF_epsilon = 1e-6, trunc_aug = TRUE,
                           add_IPW = F, add_naive_est = F,
                           n_boot = 100, boot_raw = F, alpha = 0.05,
                           boot_subject_folds = FALSE, boot_freeze_tuning = FALSE,
                           seed = NULL, name = NULL, CI_raw = F, silent = T,
                           add_contrast = F, parallel = F, n_cores = NULL){
  check_public_estimand(estimand)
  out = causalAIPWtrunc_dev(data, Q = Q, X1 = X1, X2 = X2,
                            delta1 = delta1, delta2 = delta2,
                            treatment = treatment, covars = covars,
                            estimand = estimand,
                            time_interest = time_interest,
                            time1_interest = time1_interest,
                            PS_model = PS_model, trunc_model = trunc_model,
                            time_model = time_model,
                            k = k, crossfit = crossfit, weights = weights, shuffle = shuffle,
                            PS_min = PS_min, S_min = S_min, G_min = G_min,
                            CIF_epsilon = CIF_epsilon, trunc_aug = trunc_aug,
                            add_IPW = add_IPW, add_naive_est = add_naive_est,
                            n_boot = n_boot, boot_raw = boot_raw, alpha = alpha,
                            boot_subject_folds = boot_subject_folds,
                            boot_freeze_tuning = boot_freeze_tuning,
                            seed = seed, name = name, CI_raw = CI_raw, silent = silent,
                            add_contrast = add_contrast, parallel = parallel,
                            n_cores = n_cores)
  out$call = match.call()
  out
}


#' Development version of causalAIPWtrunc()
#'
#' Same as the exported `causalAIPWtrunc()`, with the same arguments, and also accepts
#' `estimand = 'CDF_direct'`, which is under development: the same bivariate CDF as
#' `'CDF'`, estimated directly from the estimating equation with full data estimating
#' function `1(T1 <= t1, T1 < T2 <= t2) - theta` rather than through `Lambda_j^a`, so
#' that it does not need the marginal Markov assumption (see `CDF_direct_trunc()`). It
#' uses the conditional `Lambda_3(t | t1, A, Z)`, which is fitted with `T1` as a
#' covariate. The estimates are clipped to `[0, 1 - CIF_epsilon]`, and are not available
#' for the naive method (`NA`).
#' @noRd
causalAIPWtrunc_dev = function(data, Q = 'Q', X1 = 'X1', X2 = 'X2',
                               delta1 = 'delta1', delta2 = 'delta2',
                               treatment = 'A', covars = 'Z',
                               estimand = 'all',
                               time_interest = NULL,
                               time1_interest = NULL,
                               PS_model = 'logit', trunc_model = 'Cox', time_model = 'Cox',
                               k = 5, crossfit = 'auto', weights = NULL, shuffle = T,
                               PS_min = 0.1, S_min = 0.05, G_min = 0.01,
                               CIF_epsilon = 1e-6, trunc_aug = TRUE,
                               add_IPW = F, add_naive_est = F,
                               n_boot = 100, boot_raw = F, alpha = 0.05,
                               boot_subject_folds = FALSE, boot_freeze_tuning = FALSE,
                               seed = NULL, name = NULL, CI_raw = F, silent = T,
                               add_contrast = F, parallel = F, n_cores = NULL){
  if (!is.null(seed)) set.seed(seed)
  if (!isTRUE(boot_subject_folds) && !isFALSE(boot_subject_folds)) {
    stop('boot_subject_folds should be TRUE or FALSE!')
  }
  if (!isTRUE(boot_freeze_tuning) && !isFALSE(boot_freeze_tuning)) {
    stop('boot_freeze_tuning should be TRUE or FALSE!')
  }
  if (!is.data.frame(data)) stop('Input dataset should be a dataframe!')
  check_option = function(value, arg, choices){
    if (length(value) != 1 || !value %in% choices) {
      stop(arg, ' should be one of the following: ', paste(choices, collapse = ', '))
    }
  }
  check_option(PS_model, 'PS_model', c('logit', 'logit.quad', 'gbm'))
  check_option(trunc_model, 'trunc_model', c('Cox', 'Cox.quad', pcox_models(), 'KM'))
  check_option(time_model, 'time_model', c('Cox', 'Cox.quad', pcox_models()))
  estimand = expand_estimand(estimand)
  if (is.null(time1_interest) && any(c('CDF', 'CIF3_conditional', 'CDF_direct') %in% estimand)) {
    stop('Please specify time to non-terminal event (time1_interest) for CDF!')
  }
  vars = c(Q, X1, X2, delta1, delta2, treatment, covars)
  if (any(!vars %in% names(data))) {
    stop('Columns not found in data: ', paste(setdiff(vars, names(data)), collapse = ', '))
  }
  n = nrow(data)
  if (is.null(weights)) weights = rep(1, n)
  if (length(weights) != n || anyNA(weights) || any(weights < 0)) {
    stop('weights should be a nonnegative vector with one entry per row of data!')
  }
  if (length(CIF_epsilon) != 1 || is.na(CIF_epsilon) || CIF_epsilon < 0 || CIF_epsilon >= 1) {
    stop('CIF_epsilon should be a number in [0, 1)!')
  }
  if (!isTRUE(trunc_aug) && !isFALSE(trunc_aug)) stop('trunc_aug should be TRUE or FALSE!')
  if (crossfit == 'auto') crossfit = any(c(PS_model, trunc_model, time_model) %in% c('gbm', pcox_models()))
  if (crossfit && (length(k) != 1 || k < 2 || k > n)) stop('k should be an integer between 2 and nrow(data)!')

  specify_name = !is.null(name)
  # fill in default labels, e.g., name = 'myAIPW' with add_IPW = TRUE gives c('myAIPW', 'IPW')
  if (length(name) < 2) name = c(name, c('AIPWtrunc', 'IPW')[(length(name) + 1):2])
  add_trans = !boot_raw && n_boot > 0

  # clean data
  Zs = paste0('Z', seq_along(covars))
  data = data %>%
    dplyr::select(all_of(vars)) %>%
    setNames(c('Q', 'X1', 'X2', 'delta1', 'delta2', 'A', Zs)) %>%
    as.data.frame()
  check_trunc_data(data)
  data = data %>%
    # Delta = 1(T < C): T = min(T1, T2) is observed, either as the non-terminal
    # event (delta1 = 1) or as the terminal event without it (delta1 = 0, delta2 = 1)
    mutate(Delta = delta1 + (1 - delta1)*delta2,
           # status: 0=censored, 1=non-terminal event, 2=terminal event without non-terminal event
           status = ifelse(delta1 == 1, 1, 2*delta2))
  if (!is.null(time_interest)) {
    time_interest = sort(time_interest[time_interest > 0])
    if (length(time_interest) == 0) stop('time_interest should contain positive time points!')
  }
  if (!is.null(time1_interest)) time1_interest = sort(time1_interest)

  est_fun = function(dat, dat_weights, tuning = NULL){
    causalAIPWtrunc_est(dat, Zs, estimand, time_interest, time1_interest,
                        PS_model, trunc_model, time_model,
                        crossfit, k, dat_weights, shuffle, PS_min, S_min, G_min,
                        CIF_epsilon, add_IPW, add_naive_est, name, add_trans, silent,
                        add_contrast, trunc_aug, tuning)
  }
  fit = est_fun(data, weights)
  est = fit$est

  # with boot_freeze_tuning, the tuning of the original fit, summarized over the
  # cross-fitting folds (NULL for the models without tuning), for the bootstrap
  boot_tuning = NULL
  if (boot_freeze_tuning) {
    tun = fit$nuisance$tuning
    summ = function(x, f) { x = unlist(x); if (all(is.na(x))) NULL else f(x[!is.na(x)]) }
    boot_tuning = list(
      G = summ(map(tun, 'G'), function(x) exp(mean(log(x)))),
      Lambda1 = summ(map(tun, 'Lambda1'), function(x) exp(mean(log(x)))),
      Lambda2 = summ(map(tun, 'Lambda2'), function(x) exp(mean(log(x)))),
      Lambda3 = summ(map(tun, 'Lambda3'), function(x) exp(mean(log(x)))),
      trees = summ(map(tun, 'trees'), function(x) round(stats::median(x))))
  }

  est_se = NULL
  if (n_boot > 0) {
    boot_one = function(i){
      boot_index = sample(1:n, n, replace = T)
      dat_boot = data[boot_index, ]
      # with boot_subject_folds, the copies of a subject in the bootstrap sample are
      # kept in the same fold, for cross-fitting and for the CV of the pCox-type
      # models: the column .subject (the original row) is read by nuisance_trunc()
      # and fit_hazard()
      if (boot_subject_folds) dat_boot$.subject = boot_index
      cbind(boot_id = i, est_fun(dat_boot, weights[boot_index], boot_tuning)$est)
    }
    if (parallel) {
      if (is.null(n_cores)) n_cores = parallel::detectCores()
      old_plan = future::plan()
      on.exit(future::plan(old_plan), add = TRUE)
      future::plan('multisession', workers = n_cores)
      boot_results = future.apply::future_lapply(seq_len(n_boot), boot_one,
                                                 future.seed = T,
                                                 future.packages = c('causalDR')) %>%
        bind_rows()
    } else {
      boot_results = map(seq_len(n_boot), boot_one) %>% bind_rows()
    }

    if (boot_raw) {
      est_se = boot_results
    } else {
      est_se = est %>%
        pivot_longer(-c(method, time), names_to = 'estimand', values_to = 'est',
                     names_prefix = 'est_') %>%
        get_CI(get_se(boot_results), alpha = alpha, CI_raw = CI_raw)
    }
    if (!add_naive_est & !add_IPW & !specify_name) est_se = select(est_se, -method)
  }
  if (!add_naive_est & !add_IPW & !specify_name) est = select(est, -method)

  est = est %>% select(any_of(c('method', 'time')), matches('CIF|CDF')) %>%
    select(-contains('_trans'))
  if (!is.null(est_se) && !boot_raw) est_se = filter(est_se, str_detect(estimand, 'CIF|CDF'))

  list(est = est,
       est_se = est_se,
       dLambda = fit$dLambda,
       runtime = fit$runtime,
       call = match.call())
}
