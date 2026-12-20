library(survival)

test_that('cum_step evaluates a right-continuous step function', {
  expect_equal(cum_step(c(1, 2, 4), c(0.1, 0.2, 0.3), c(0, 1, 1.5, 2, 5)),
               c(0, 0.1, 0.1, 0.3, 0.6))
})

test_that('breslow and fit_hazard match survival for (start, stop] data', {
  set.seed(1)
  n = 80
  start = runif(n)
  stop = start + rexp(n)
  event = rbinom(n, 1, 0.7)
  weights = runif(n, 0.5, 2)
  dat = data.frame(A = rbinom(n, 1, 0.5), Z1 = rnorm(n))

  # with lp = 0 the Breslow estimator is the weighted Nelson-Aalen estimator
  base_cumhaz = breslow(start, stop, event, rep(0, n), weights)
  km = survfit(Surv(start, stop, event) ~ 1, weights = weights)
  expect_equal(cum_step(base_cumhaz$time, base_cumhaz$jump, km$time), km$cumhaz)

  hz = fit_hazard(dat, start, stop, event, weights, vars = c('A', 'Z1'))
  cox = coxph(Surv(start, stop, event) ~ A + Z1, data = dat, weights = weights,
              ties = 'breslow', timefix = F)
  base = basehaz(cox, centered = F)
  expect_equal(unname(hz$beta), unname(coef(cox)))
  expect_equal(cum_step(hz$base_cumhaz$time, hz$base_cumhaz$jump, base$time), base$hazard)
})

test_that('eval_S_D gives the left limit of the Kaplan-Meier curve', {
  dat = data.frame(Q = 0, X2 = c(1, 2, 3, 4, 1, 2), delta2 = c(0, 1, 0, 1, 0, 0),
                   A = c(0, 0, 0, 0, 1, 1))
  S_D_fit = fit_S_D(dat, rep(1, 6))
  # arm 0: censorings at 1 and 3 among risk sets of size 4 and 2
  expect_equal(eval_S_D(S_D_fit, c(1, 1.5, 3, 3.5), rep(0, 4)), c(1, 3/4, 3/4, 3/8))
  expect_equal(eval_S_D(S_D_fit, c(1, 2, 2.5), rep(1, 3)), c(1, 1/2, 0))

  # no censoring in an arm: S_D = 1 without a warning
  dat_uncensored = mutate(dat, delta2 = replace(delta2, A == 1, 1))
  expect_no_warning(S_D_fit <- fit_S_D(dat_uncensored, rep(1, 6)))
  expect_equal(eval_S_D(S_D_fit, c(0.5, 3), rep(1, 2)), c(1, 1))

  # an empty arm: S_D = 1 with a warning
  expect_warning(S_D_fit <- fit_S_D(dat, as.numeric(dat$A == 0)), 'No subjects with A = 1')
  expect_equal(eval_S_D(S_D_fit, c(0.5, 3), rep(1, 2)), c(1, 1))
})

test_that('eval_G on a grid agrees with subject-specific evaluation', {
  set.seed(2)
  dat = sim_data_trunc(n = 150)$dat %>%
    mutate(Delta = delta1 + (1 - delta1)*delta2)
  grid = sort(unique(c(dat$Q, dat$X1, dat$X2)))
  S_D_fit = fit_S_D(dat, rep(1, nrow(dat)))
  G_fit = fit_G(dat, rep(1, nrow(dat)), S_D_fit, c('Z1', 'Z2'), 'Cox',
                tau0 = max(grid) + 1, S_min = 0.05)
  G_grid = eval_G(G_fit, dat, grid, on_grid = T)
  index_X1 = match(dat$X1, grid)
  expect_equal(G_grid[cbind(seq_len(nrow(dat)), index_X1)], eval_G(G_fit, dat, dat$X1))
  expect_true(all(G_grid >= 0 & G_grid <= 1))
  expect_true(all(apply(G_grid, 1, diff) >= -1e-12))

  # G is 0 below the smallest truncation time and 1 at the end of the grid, so its
  # jumps on the grid, starting from 0, carry the full mass
  q1 = min(dat$Q[dat$Delta == 1])
  expect_true(all(G_grid[, grid < q1] == 0))
  expect_true(all(G_grid[, grid >= q1] > 0))
  dG = G_grid - cbind(0, G_grid[, -length(grid)])
  expect_equal(rowSums(dG), rep(1, nrow(dat)))
  # G jumps exactly at the observed truncation times of the subjects with Delta = 1,
  # which fails if the jump at Q is put on the wrong side of the grid point Q
  expect_equal(which(colSums(dG) > 0), match(sort(unique(dat$Q[dat$Delta == 1])), grid))
})

test_that('eval_G puts the remaining mass at a point mass of Q at 0', {
  set.seed(3)
  dat = sim_data_trunc(n = 200, Q_model = 'reverse_PH_point_mass')$dat %>%
    mutate(Delta = delta1 + (1 - delta1)*delta2)
  grid = sort(unique(c(dat$Q, dat$X1, dat$X2)))
  S_D_fit = fit_S_D(dat, rep(1, nrow(dat)))
  G_fit = fit_G(dat, rep(1, nrow(dat)), S_D_fit, c('Z1', 'Z2'), 'Cox',
                tau0 = max(grid) + 1, S_min = 0.05)
  G_grid = eval_G(G_fit, dat, grid, on_grid = T)
  # grid[1] = 0 is the point mass, and the reverse hazard dG(0)/G(0) is 1
  expect_equal(grid[1], 0)
  expect_true(all(G_grid[, 1] > 0))
  expect_equal(eval_G(G_fit, dat, rep(-1e-8, nrow(dat))), rep(0, nrow(dat)))
})

test_that('fit_G with model KM gives the Lynden-Bell estimator within each arm', {
  # arm 0 without censoring: the risk sets {Q <= q < T} at q = 1.3, 0.7, 0.1 contain
  # 3, 2 and 1 subjects, so G jumps by the factors 2/3, 1/2 and 0 going down from 1.3.
  # tau0 - (tau0 - 0.7) > 0.7 in floating point, which would put the jump at 0.7 on
  # the wrong side if G were evaluated on the original time scale
  dat = data.frame(Q = c(0.1, 0.7, 1.3, 0.2, 0.5), X1 = c(3, 4, 4.6, 2, 3), A = c(0, 0, 0, 1, 1),
                   Z1 = 0, delta1 = 0, delta2 = 1, Delta = 1) %>%
    mutate(X2 = X1)
  tau0 = 5.6
  expect_gt(tau0 - (tau0 - 0.7), 0.7)
  S_D_fit = fit_S_D(dat, rep(1, 5))
  G_fit = fit_G(dat, rep(1, 5), S_D_fit, 'Z1', 'KM', tau0 = tau0, S_min = 0.05)
  t = c(0, 0.1, 0.5, 0.7, 1, 1.3, 2)
  expect_equal(eval_G(G_fit, dat[1, ], t, on_grid = T)[1, ], c(0, 1/3, 1/3, 2/3, 2/3, 1, 1))
  # arm 1: risk sets of size 2 and 1 at q = 0.5 and 0.2
  expect_equal(eval_G(G_fit, dat[4, ], c(0.1, 0.2, 0.3, 0.5), on_grid = T)[1, ],
               c(0, 1/2, 1/2, 1))
  expect_equal(eval_G(G_fit, dat, dat$Q), c(1/3, 2/3, 1, 1/2, 1))

  # with censoring and weights: G depends on A only, the grid and subject-specific
  # evaluations agree, and G is a CDF
  set.seed(4)
  dat = sim_data_trunc(n = 200)$dat %>%
    mutate(Delta = delta1 + (1 - delta1)*delta2)
  grid = sort(unique(c(dat$Q, dat$X1, dat$X2)))
  weights = runif(nrow(dat), 0.5, 2)
  S_D_fit = fit_S_D(dat, weights)
  G_fit = fit_G(dat, weights, S_D_fit, c('Z1', 'Z2'), 'KM', tau0 = max(grid) + 1,
                S_min = 0.05)
  G_grid = eval_G(G_fit, dat, grid, on_grid = T)
  for (a in 0:1){
    rows = which(dat$A == a)
    expect_equal(G_grid[rows, ], G_grid[rep(rows[1], length(rows)), ])
  }
  index_X1 = match(dat$X1, grid)
  expect_equal(G_grid[cbind(seq_len(nrow(dat)), index_X1)], eval_G(G_fit, dat, dat$X1))
  expect_true(all(G_grid >= 0 & G_grid <= 1))
  expect_true(all(apply(G_grid, 1, diff) >= 0))
  expect_equal(G_grid[, length(grid)], rep(1, nrow(dat)))
})

test_that('trunc_aug_cpp matches a brute-force evaluation of its definitions', {
  set.seed(3)
  n = 4; m = 7
  S = t(apply(matrix(runif(n*m, 0.9, 1), n), 1, cumprod))
  dLambda1 = matrix(rbinom(n*m, 1, 0.6)*runif(n*m, 0, 0.2), n)
  lp3 = matrix(rnorm(n*m, 0, 0.3), n)
  dB3 = matrix(runif(m, 0, 0.2), n, m, byrow = T)
  B3 = row_cumsum(dB3)
  G = t(apply(matrix(runif(n*m, 0.5, 1), n), 1, function(x) sort(x)))
  dG = G - cbind(0.3, G[, -m])
  index_Q = c(0L, 1L, 2L, 0L)
  index_X1 = c(3L, 5L, 6L, 2L)
  need_m = c(T, T, F, T)
  k_target = c(1L, 3L, 4L, 6L)
  S_min = 0.05; G_min = 0.01

  out = trunc_aug_cpp(S, dLambda1, lp3, B3, dB3, G, dG, index_Q, index_X1, need_m, k_target, S_min, G_min)

  # 0-based grid index j is column j + 1
  for (i in 1:n){
    b = function(u, k){
      S_minus = if (u > 0) S[i, u] else 1
      B3_minus = if (k > 0) B3[i, k] else 0
      S_minus*dLambda1[i, u + 1]*exp(-(B3_minus - B3[i, u + 1])*exp(lp3[i, u + 1]))
    }
    R = function(v, k) sum(map_dbl(0:(m - 1), ~if (.x <= v && .x < k) b(.x, k) else 0))
    rho = function(v, k) sum(map_dbl(0:(m - 1), ~if (.x <= v && .x < k)
      b(.x, k)*exp(lp3[i, .x + 1])*dB3[i, k + 1] else 0))
    g = function(v) dG[i, v + 1]/(max(S[i, v + 1], S_min)*max(G[i, v + 1], G_min)^2)
    SG_Q = max(S[i, index_Q[i] + 1], S_min)*max(G[i, index_Q[i] + 1], G_min)
    for (kk in seq_along(k_target)){
      k = k_target[kk]
      expect_equal(out$R_diagonal[i, kk], R(k, k))
      expect_equal(out$rho_diagonal[i, kk], rho(k, k))
      if (need_m[i] && index_Q[i] < k) {
        v_seq = index_Q[i]:(min(index_X1[i], k) - 1)
        m3 = R(index_Q[i], k)/SG_Q - sum(map_dbl(v_seq, ~R(.x, k)*g(.x)))
        m4 = rho(index_Q[i], k)/SG_Q - sum(map_dbl(v_seq, ~rho(.x, k)*g(.x)))
      } else {
        m3 = m4 = 0
      }
      expect_equal(out$m3[i, kk], m3)
      expect_equal(out$m4[i, kk], m4)
    }
  }
})

test_that('CIF_from_dLambda computes the CIFs from the hazard jumps', {
  dL = cbind(c(0.1, 0.2), c(0.05, 0.1), c(0.3, 0.4))
  out = CIF_from_dLambda(list(dL, dL), grid_k = c(1, 2), time_interest = c(1, 2),
                         time1_interest = 1, estimand = c('all', 'CIF3_conditional'),
                         add_contrast = T)
  S1 = exp(-0.15)
  expect_equal(out$est_CIF1_0, c(0.1, 0.1 + S1*0.2))
  expect_equal(out$est_CIF2_1, c(0.05, 0.05 + S1*0.1))
  expect_equal(out$est_CIF3_conditional_0, c(0, 1 - exp(-0.4)))
  # joint CDF(1, t2): dCIF1(1) = 0.1 times 1 - exp{Lambda3(1) - Lambda3(t2)}
  expect_equal(out$est_CDF_0, c(0, 0.1*(1 - exp(-0.4))))
  expect_equal(out$est_CIF1_diff, c(0, 0))
  # 'all' gives CIF1, CIF2 and CDF only
  out_all = CIF_from_dLambda(list(dL, dL), grid_k = c(1, 2), time_interest = c(1, 2),
                             time1_interest = 1, estimand = 'all', add_contrast = F)
  expect_named(out_all, c('time', paste0('est_', rep(c('CIF1', 'CIF2', 'CDF'), each = 2), '_', 0:1)))
  # for t1 > t2, CDF(t1, t2) equals CDF(t2, t2)
  out_t1 = CIF_from_dLambda(list(dL, dL), grid_k = c(1, 2), time_interest = c(1, 2),
                            time1_interest = c(1, 2, 5), estimand = 'CDF', add_contrast = F)
  expect_equal(out_t1$est_CDF_0.T1.3, c(out_t1$est_CDF_0.T1.1[1], out_t1$est_CDF_0.T1.2[2]))
  # CDF is nondecreasing in t1 and at most CIF1(t1)
  expect_true(all(out_t1$est_CDF_0.T1.2 >= out_t1$est_CDF_0.T1.1))
  expect_true(all(out_t1$est_CDF_0.T1.1 <= out$est_CIF1_0[1]))
})

test_that('CIF_from_dLambda caps the CIFs at 1 - CIF_epsilon', {
  # a jump of 1.5 in Lambda2 gives CIF2 = 1.5 without the cap
  dL = cbind(c(0, 0), c(1.5, 0), c(0, 50))
  out = CIF_from_dLambda(list(dL, dL), grid_k = c(1, 2), time_interest = c(1, 2),
                         time1_interest = 1, estimand = c('all', 'CIF3_conditional'),
                         add_contrast = F, CIF_epsilon = 1e-6)
  expect_equal(out$est_CIF2_0, c(1, 1) - 1e-6)
  expect_equal(out$est_CIF3_conditional_1, c(0, 1 - 1e-6))
  # no non-terminal events, so the joint CDF is 0
  expect_equal(out$est_CDF_1, c(0, 0))
  expect_equal(out$est_CIF1_0, c(0, 0))
  # the log-log transformation is finite, and also applied to CIF3_conditional
  trans = transform_est(out)
  expect_true(all(is.finite(trans$est_CIF2_0_trans)))
  expect_true(all(is.finite(trans$est_CIF3_conditional_1_trans)))
})

test_that('causalAIPWtrunc returns valid estimates', {
  set.seed(4)
  dat = sim_data_trunc(n = 200)$dat
  fit = causalAIPWtrunc(dat, covars = c('Z1', 'Z2'), time_interest = c(2, 3),
                        time1_interest = 1.5, add_IPW = T, add_naive_est = T,
                        name = 'myAIPW', n_boot = 0)
  expect_equal(unique(fit$est$method), c('myAIPW', 'IPW', 'naive'))
  expect_named(fit$est, c('method', 'time', paste0('est_', rep(c('CIF1', 'CIF2', 'CDF'), each = 2), '_', 0:1)))
  CIF = as.matrix(fit$est[, -(1:2)])
  expect_true(all(CIF >= 0 & CIF <= 1))
  expect_named(fit$dLambda, c('myAIPW', 'IPW', 'naive'))
})

test_that('causalAIPWtrunc rejects invalid input', {
  set.seed(5)
  dat = sim_data_trunc(n = 50)$dat
  run = function(d = dat, covars = c('Z1', 'Z2'), ...){
    causalAIPWtrunc(d, covars = covars, estimand = 'CIF1', n_boot = 0, ...)
  }
  expect_error(run(covars = 'W'), 'Columns not found')
  expect_error(run(weights = rep(1, 3)), 'weights')
  expect_error(run(PS_model = 'RF'), 'PS_model')
  expect_error(run(mutate(dat, Q = X1)), 'Q < X1')
  expect_error(run(mutate(dat, A = A + 1)), '0/1')
  expect_error(run(mutate(dat, Z1 = replace(Z1, 1, NA))), 'NA')
  expect_error(run(time_interest = -1), 'positive')
  expect_error(run(CIF_epsilon = 1), 'CIF_epsilon')
  expect_error(causalAIPWtrunc(dat, covars = c('Z1', 'Z2'), n_boot = 0), 'non-terminal')
})

test_that('a tie X1 = X2 with delta1 = delta2 = 1 is not a Lambda3 event', {
  set.seed(7)
  dat = sim_data_trunc(n = 150)$dat
  i = which(dat$delta1 == 1 & dat$delta2 == 1)[1]
  # subject i with both events at X1 (a tie), or censored at X1 (delta2 = 0)
  tie = mutate(dat, X2 = replace(X2, i, X1[i]))
  censored = mutate(tie, delta2 = replace(delta2, i, 0))
  run = function(d){
    causalAIPWtrunc(d, covars = c('Z1', 'Z2'), time1_interest = 1.5,
                    add_naive_est = TRUE, n_boot = 0)
  }
  fit_tie = expect_no_error(run(tie))
  fit_censored = run(censored)
  # neither has risk time after X1, so the naive Lambda3 jumps agree; the naive
  # estimator does not use S_D, which differs as delta2 also enters its Kaplan-Meier
  expect_equal(fit_tie$dLambda$naive[, c('dLambda3_0', 'dLambda3_1')],
               fit_censored$dLambda$naive[, c('dLambda3_0', 'dLambda3_1')])
})

test_that('dLambda_trunc rejects nuisance estimates on a different grid or data', {
  set.seed(6)
  dat = sim_data_trunc(n = 80)$dat %>%
    select(Q, X1, X2, delta1, delta2, A, Z1, Z2) %>%
    as.data.frame() %>%
    mutate(Delta = delta1 + (1 - delta1)*delta2,
           status = ifelse(delta1 == 1, 1, 2*delta2))
  grid = sort(unique(c(dat$Q, dat$X1, dat$X2)))
  nuisance = nuisance_trunc(dat, grid, rep(1, nrow(dat)), c('Z1', 'Z2'))
  run = function(d = dat, g = grid){
    dLambda_trunc(d, g, nuisance, a = 1, kmax = 5, weights = rep(1, nrow(d)),
                  S_min = 0.05, G_min = 0.01)
  }
  expect_no_error(run())
  expect_error(run(g = grid[-1]), 'grid must contain')
  expect_error(run(d = dat[-1, ]), 'do not match')
})

test_that('trunc_aug = FALSE drops the augmentation for truncation only', {
  set.seed(7)
  dat = sim_data_trunc(n = 120)$dat %>%
    select(Q, X1, X2, delta1, delta2, A, Z1, Z2) %>%
    as.data.frame() %>%
    mutate(Delta = delta1 + (1 - delta1)*delta2,
           status = ifelse(delta1 == 1, 1, 2*delta2))
  grid = sort(unique(c(dat$Q, dat$X1, dat$X2)))
  nuisance = nuisance_trunc(dat, grid, rep(1, nrow(dat)), c('Z1', 'Z2'),
                            trunc_model = 'KM')
  kmax = length(grid)
  w = rep(1, nrow(dat))
  run = function(a, trunc_aug){
    dLambda_trunc(dat, grid, nuisance, a = a, kmax = kmax, weights = w, S_min = 0.05,
                  G_min = 0.01, trunc_aug = trunc_aug)
  }
  for (a in 0:1) {
    full = run(a, TRUE)
    aiptw = run(a, FALSE)
    # IPW and naive do not involve the augmentation
    expect_equal(aiptw$IPW, full$IPW)
    expect_equal(aiptw$naive, full$naive)
    # Lambda1 by hand: omega (dN - Y dLambda) plus the augmentation for treatment only,
    # W = Delta/S_D(X1 - Q) (1 - 1(A = a)/pi_a)/G(X1)
    n = nrow(dat)
    iQ = match(dat$Q, grid); iX1 = match(dat$X1, grid)
    k = matrix(1:kmax, n, kmax, byrow = TRUE)
    G = pmax(nuisance$G, 0.01)
    pi_a = if (a == 1) nuisance$PS else 1 - nuisance$PS
    IPTW = (dat$A == a)/pi_a
    omega = IPTW*dat$Delta/(G*nuisance$S_D_X1)
    W = dat$Delta/nuisance$S_D_X1*(1 - IPTW)/G[cbind(1:n, iX1)]
    S_a = exp(-nuisance$Lambda1[[a + 1]] - nuisance$Lambda2[[a + 1]])
    S_minus = cbind(1, S_a[, -kmax])
    dL1 = nuisance$Lambda1[[a + 1]] - cbind(0, nuisance$Lambda1[[a + 1]][, -kmax])
    Y1 = (iQ < k) & (iX1 >= k)
    dN1 = dat$delta1*(iX1 == k)
    expected = (colSums(omega*dN1) + colSums(W*S_minus*dL1))/
      (colSums(omega*Y1) + colSums(W*S_minus))
    expect_equal(aiptw$AIPW[, 'dLambda1'], expected)
    # the full estimator differs, since it also augments for truncation
    expect_false(isTRUE(all.equal(aiptw$AIPW, full$AIPW)))
  }
})

test_that('causalAIPWtrunc with trunc_aug = FALSE returns valid estimates', {
  set.seed(8)
  dat = sim_data_trunc(n = 200)$dat
  fit = causalAIPWtrunc(dat, covars = c('Z1', 'Z2'), time_interest = c(2, 3),
                        time1_interest = 1.5, trunc_model = 'KM', trunc_aug = FALSE,
                        name = 'AIPTW', n_boot = 2)
  expect_equal(unique(fit$est$method), 'AIPTW')
  CIF = as.matrix(fit$est[, -(1:2)])
  expect_true(all(CIF >= 0 & CIF <= 1))
  expect_error(causalAIPWtrunc(dat, covars = c('Z1', 'Z2'), time1_interest = 1.5,
                               trunc_aug = NA, n_boot = 0), 'trunc_aug')
})

test_that('the misspecified models use the squared covariates', {
  dat = data.frame(A = c(0, 1, 1, 0), Z1 = c(-1, 2, 0.5, 3), T1 = c(1, 2, 3, 4))
  X = make_design(dat, c('A', 'Z1', 'T1'), 'Cox.quad')$X
  # Z1 is squared, A and T1 enter linearly; 'var' keeps the variable names
  expect_equal(unname(X[, 2]), dat$Z1^2)
  expect_equal(unname(X[, 1]), dat$A)
  expect_equal(unname(X[, 3]), dat$T1)
  expect_equal(attr(X, 'var'), c('A', 'Z1', 'T1'))

  set.seed(8)
  sim = sim_data_trunc(n = 200)$dat
  for (model in c('logit.quad', 'Cox.quad')) {
    args = list(covars = c('Z1', 'Z2'), time_interest = c(2, 3), time1_interest = 1.5,
                add_IPW = TRUE, n_boot = 0)
    if (model == 'logit.quad') args$PS_model = model
    else args[c('trunc_model', 'time_model')] = model
    fit = expect_no_error(do.call(causalAIPWtrunc, c(list(sim), args)))
    CIF = as.matrix(fit$est[, -(1:2)])
    expect_true(all(CIF >= 0 & CIF <= 1))
  }
  # other model names are still rejected
  expect_error(causalAIPWtrunc(sim, covars = c('Z1', 'Z2'), PS_model = 'logit.cube',
                               time1_interest = 1.5, n_boot = 0), 'PS_model')
})

test_that('pCox.int has the regressors of Wang et al. (2025) and runs', {
  set.seed(9)
  sim = sim_data_trunc(n = 200)$dat
  sim$T1 = sim$X1
  des = make_design(sim, c('A', 'Z1', 'Z2'), 'pCox.int')
  X = des$X
  # 1 + 2*7 main columns, 14 squares, choose(15, 2) products: 134 in Wang et al.
  expect_equal(ncol(X), 134)
  expect_equal(ncol(make_design(sim, c('A', 'Z1', 'Z2', 'T1'), 'pCox.int')$X), 274)
  # only the main term of A is unpenalized (var 'A')
  expect_equal(sum(attr(X, 'var') == 'A'), 1)
  expect_equal(unname(X[, 'Z1_ns1^2']), unname(X[, 'Z1_ns1'])^2)
  expect_equal(unname(X[, 'A:Z2_ns3']), sim$A*unname(X[, 'Z2_ns3']))
  # the stored bases reproduce the design on the training data
  expect_equal(unname(make_design(sim, c('A', 'Z1', 'Z2'), 'pCox.int', des$basis)$X), unname(X))

  fit = expect_no_error(causalAIPWtrunc(sim, covars = c('Z1', 'Z2'), time_interest = c(2, 3),
                                        time1_interest = 1.5, PS_model = 'logit',
                                        trunc_model = 'pCox.int', time_model = 'pCox.int',
                                        n_boot = 0))
  CIF = as.matrix(fit$est[, -(1:2)])
  expect_true(all(CIF >= 0 & CIF <= 1))
})

test_that('pCox.int2 and pCox.int3 have 5-df pCox.int columns and a weaker main penalty', {
  set.seed(9)
  sim = sim_data_trunc(n = 200)$dat
  sim$T1 = sim$X1
  X2 = make_design(sim, c('A', 'Z1', 'Z2'), 'pCox.int2')$X
  # 1 + 2*5 main columns, 10 squares, choose(11, 2) products
  expect_equal(ncol(X2), 76)
  expect_equal(unname(make_design(sim, c('A', 'Z1', 'Z2'), 'pCox.int3')$X), unname(X2))
  main = attr(X2, 'main')
  expect_equal(colnames(X2)[main], c('A', paste0('Z1_ns', 1:5), paste0('Z2_ns', 1:5)))
  X3 = make_design(sim, c('A', 'Z1', 'Z2', 'T1'), 'pCox.int2')$X
  expect_equal(ncol(X3), 151)
  expect_equal(sum(attr(X3, 'main')), 16)
  # factors: A 0; main columns of Z1, Z2 0 (pCox.int2) or 0.001 (pCox.int3); the main
  # columns of T1, the squares and the products 1; for pCox.int, only A is 0
  free = c(paste0('Z1_ns', 1:5), paste0('Z2_ns', 1:5))
  for (m in c('pCox.int2', 'pCox.int3')) {
    pf = setNames(pcox_penalty_factor(X3, m), colnames(X3))
    expect_equal(unname(pf['A']), 0)
    expect_true(all(pf[free] == c(pCox.int2 = 0, pCox.int3 = 0.001)[[m]]))
    expect_true(all(pf[setdiff(colnames(X3), c('A', free))] == 1))
  }
  expect_equal(colnames(X3)[pcox_penalty_factor(X3, 'pCox.int') == 0], 'A')

  for (m in c('pCox.int2', 'pCox.int3')) {
    fit_m = fit_hazard(sim, start = sim$Q, stop = sim$X1, event = sim$delta1,
                       weights = rep(1, nrow(sim)), vars = c('A', 'Z1', 'Z2'), model = m)
    expect_true(is.logical(fit_m$fallback))
    if (!fit_m$fallback) expect_equal(length(fit_m$beta), 76)
    # small samples may need the fallback (with a warning), but never an error
    fit = expect_no_error(suppressWarnings(causalAIPWtrunc(
      sim, covars = c('Z1', 'Z2'), time_interest = c(2, 3), time1_interest = 1.5,
      PS_model = 'logit', trunc_model = m, time_model = m, n_boot = 0)))
    CIF = as.matrix(fit$est[, -(1:2)])
    expect_true(all(CIF >= 0 & CIF <= 1))
  }
})

test_that('causalAIPWtrunc runs with trunc_model KM, which is only a model for G', {
  set.seed(9)
  sim = sim_data_trunc(n = 200)$dat
  fit = expect_no_error(causalAIPWtrunc(sim, covars = c('Z1', 'Z2'), trunc_model = 'KM',
                                        time_interest = c(2, 3), time1_interest = 1.5,
                                        add_IPW = TRUE, n_boot = 0))
  CIF = as.matrix(fit$est[, -(1:2)])
  expect_true(all(CIF >= 0 & CIF <= 1))
  expect_error(causalAIPWtrunc(sim, covars = c('Z1', 'Z2'), time_model = 'KM',
                               time1_interest = 1.5, n_boot = 0), 'time_model')
})

test_that('breslow handles event times that differ only beyond 15 digits', {
  # as.character() maps both stop times to '1', which once gave duplicated factor
  # levels; such times arise on the reversed time scale tau0 - Q of fit_G()
  stop = c(1, 1 + 4e-16, 2, 3)
  expect_true(length(unique(stop)) == 4 && as.character(stop[1]) == as.character(stop[2]))
  bh = breslow(start = rep(0, 4), stop = stop, event = c(1, 1, 1, 0), lp = rep(0, 4),
               weights = rep(1, 4))
  # risk sets 4, 3, 2 at the three distinct event times
  expect_equal(bh$time, stop[1:3])
  expect_equal(bh$jump, c(1/4, 1/3, 1/2))
})

test_that("boot_subject_folds keeps the copies of a subject in one fold and leaves the point estimate unchanged", {
  set.seed(11)
  d = sim_data_trunc(n = 200)$dat
  fit = function(subj) suppressWarnings(causalAIPWtrunc(
    d, covars = c('Z1', 'Z2'), time_interest = c(1.5, 2), time1_interest = 1.5,
    PS_model = 'logit', trunc_model = 'pCox', time_model = 'pCox', n_boot = 2,
    boot_raw = TRUE, seed = 3, boot_subject_folds = subj))
  a = fit(FALSE); b = fit(TRUE)
  expect_equal(a$est, b$est)
  expect_equal(nrow(a$est_se), nrow(b$est_se))
  expect_error(fit(NA), 'boot_subject_folds')

  # CV folds of a bootstrap sample with .subject: one fold per subject
  idx = sample(nrow(d), nrow(d), replace = TRUE)
  db = d[idx, ]
  db$.subject = idx
  # record the foldid that fit_hazard() passes to cv.glmnet()
  rec = new.env()
  trace(glmnet::cv.glmnet, bquote(assign('foldid', foldid, envir = .(rec))),
        print = FALSE, where = asNamespace('glmnet'))
  on.exit(untrace(glmnet::cv.glmnet, where = asNamespace('glmnet')), add = TRUE)
  fit_hazard(db, db$Q, db$X1, db$delta1, rep(1, nrow(db)), c('A', 'Z1', 'Z2'), 'pCox')
  expect_length(rec$foldid, nrow(db))
  expect_true(all(tapply(rec$foldid, db$.subject, function(z) length(unique(z))) == 1))
})

test_that("predict_lp() uses all fitted columns, including products of two variables", {
  set.seed(21)
  d = sim_data_trunc(n = 300)$dat
  for (m in c('pCox', 'pCox.int', 'pCox.int3', 'pCox.int5', 'pCox.lin7', 'pCox.cross5', 'pCox.cross5.def')) {
    f = suppressWarnings(fit_hazard(d, d$Q, d$X1, d$delta1, rep(1, nrow(d)),
                                    c('A', 'Z1', 'Z2'), m))
    X = make_design(d, f$vars, f$model, f$basis)$X
    expect_equal(predict_lp(f, d), as.vector(X %*% f$beta), tolerance = 1e-10)
  }
})

test_that("pCox.int5 has the 5-df pCox.int columns under the single penalty", {
  set.seed(23)
  d = sim_data_trunc(n = 300)$dat
  d$T1 = d$X1
  X = make_design(d, c('A', 'Z1', 'Z2'), 'pCox.int5')$X
  # 11 main columns (A and 5 + 5 spline columns), 10 squares, choose(11, 2) = 55 products
  expect_equal(ncol(X), 76)
  expect_equal(unname(X), unname(make_design(d, c('A', 'Z1', 'Z2'), 'pCox.int2')$X))
  expect_equal(pcox_penalty_factor(X, 'pCox.int5'), ifelse(attr(X, 'var') == 'A', 0, 1))
  expect_equal(ncol(make_design(d, c('A', 'Z1', 'Z2', 'T1'), 'pCox.int5')$X), 151)
  fit = suppressWarnings(causalAIPWtrunc(d, covars = c('Z1', 'Z2'), time_interest = c(1.5, 2),
          time1_interest = 1.5, PS_model = 'logit', trunc_model = 'pCox.int5',
          time_model = 'pCox.int5', n_boot = 0))
  expect_true(all(is.finite(as.matrix(fit$est[, -1]))))
})

test_that("pCox.cross5 has 5-df splines and the products across variables only", {
  set.seed(24)
  d = sim_data_trunc(n = 300)$dat
  d$T1 = d$X1
  X = make_design(d, c('A', 'Z1', 'Z2'), 'pCox.cross5')$X
  # 11 main columns, A x Z1 (5), A x Z2 (5), Z1 x Z2 (25)
  expect_equal(ncol(X), 11 + 5 + 5 + 25)
  var = attr(X, 'var')
  expect_equal(sum(!attr(X, 'main')), 35)
  expect_true(all(grepl(':', var[!attr(X, 'main')])))   # no squares, no within-variable products
  expect_equal(unname(X[, 'Z1_ns2:Z2_ns3']), unname(X[, 'Z1_ns2']*X[, 'Z2_ns3']))
  # the cross-variable columns are those of pCox.int5
  X5 = make_design(d, c('A', 'Z1', 'Z2'), 'pCox.int5')$X
  expect_equal(unname(X[, colnames(X)]), unname(X5[, colnames(X)]))
  expect_equal(pcox_penalty_factor(X, 'pCox.cross5'), ifelse(var == 'A', 0, 1))
  # with T1: 16 main columns, A x (Z1, Z2, T1) 15, three spline x spline blocks 75
  expect_equal(ncol(make_design(d, c('A', 'Z1', 'Z2', 'T1'), 'pCox.cross5')$X), 106)
  fit = suppressWarnings(causalAIPWtrunc(d, covars = c('Z1', 'Z2'), time_interest = c(1.5, 2),
          time1_interest = 1.5, PS_model = 'logit', trunc_model = 'pCox.cross5',
          time_model = 'pCox.cross5', n_boot = 0))
  expect_true(all(is.finite(as.matrix(fit$est[, -1]))))
})

test_that("pCox.int5.def has the pCox.int5 columns and uses the cv.glmnet defaults", {
  set.seed(25)
  d = sim_data_trunc(n = 300)$dat
  X = make_design(d, c('A', 'Z1', 'Z2'), 'pCox.int5.def')$X
  expect_equal(ncol(X), 76)
  expect_equal(unname(X[, colnames(X)]),
               unname(make_design(d, c('A', 'Z1', 'Z2'), 'pCox.int5')$X[, colnames(X)]))
  expect_equal(pcox_penalty_factor(X, 'pCox.int5.def'), ifelse(attr(X, 'var') == 'A', 0, 1))
  # the arguments of cv.glmnet(): no nlambda or lambda.min.ratio, 10 folds
  rec = new.env()
  trace(glmnet::cv.glmnet, bquote({assign('nfolds', nfolds, envir = .(rec))
                                   assign('args', names(list(...)), envir = .(rec))}),
        print = FALSE, where = asNamespace('glmnet'))
  on.exit(untrace(glmnet::cv.glmnet, where = asNamespace('glmnet')), add = TRUE)
  suppressWarnings(fit_hazard(d, d$Q, d$X1, d$delta1, rep(1, nrow(d)), c('A', 'Z1', 'Z2'),
                              'pCox.int5.def'))
  expect_equal(rec$nfolds, 10)
  expect_false(any(c('nlambda', 'lambda.min.ratio') %in% rec$args))
  suppressWarnings(fit_hazard(d, d$Q, d$X1, d$delta1, rep(1, nrow(d)), c('A', 'Z1', 'Z2'),
                              'pCox.int'))
  expect_equal(rec$nfolds, 5)
  expect_true(all(c('nlambda', 'lambda.min.ratio') %in% rec$args))
})

test_that("pCox.cross5.def has the pCox.cross5 columns and uses the cv.glmnet defaults", {
  set.seed(26)
  d = sim_data_trunc(n = 300)$dat
  d$T1 = d$X1
  X = make_design(d, c('A', 'Z1', 'Z2'), 'pCox.cross5.def')$X
  expect_equal(ncol(X), 46)
  expect_equal(unname(X[, colnames(X)]),
               unname(make_design(d, c('A', 'Z1', 'Z2'), 'pCox.cross5')$X[, colnames(X)]))
  expect_equal(colnames(X), colnames(make_design(d, c('A', 'Z1', 'Z2'), 'pCox.cross5')$X))
  expect_equal(ncol(make_design(d, c('A', 'Z1', 'Z2', 'T1'), 'pCox.cross5.def')$X), 106)
  expect_equal(pcox_penalty_factor(X, 'pCox.cross5.def'), ifelse(attr(X, 'var') == 'A', 0, 1))
  rec = new.env()
  trace(glmnet::cv.glmnet, bquote({assign('nfolds', nfolds, envir = .(rec))
                                   assign('args', names(list(...)), envir = .(rec))}),
        print = FALSE, where = asNamespace('glmnet'))
  on.exit(untrace(glmnet::cv.glmnet, where = asNamespace('glmnet')), add = TRUE)
  suppressWarnings(fit_hazard(d, d$Q, d$X1, d$delta1, rep(1, nrow(d)), c('A', 'Z1', 'Z2'),
                              'pCox.cross5.def'))
  expect_equal(rec$nfolds, 10)
  expect_false(any(c('nlambda', 'lambda.min.ratio') %in% rec$args))
})

test_that("pCox.lin7 has 7-df splines and the products of pairs of variables", {
  set.seed(22)
  d = sim_data_trunc(n = 300)$dat
  d$T1 = d$X1
  X = make_design(d, c('A', 'Z1', 'Z2'), 'pCox.lin7')$X
  expect_equal(ncol(X), 1 + 7 + 7 + 3)
  expect_equal(colnames(X)[16:18], c('A:Z1', 'A:Z2', 'Z1:Z2'))
  expect_equal(unname(X[, 'A:Z1']), d$A*d$Z1)
  expect_equal(pcox_penalty_factor(X, 'pCox.lin7'), ifelse(attr(X, 'var') == 'A', 0, 1))
  X3 = make_design(d, c('A', 'Z1', 'Z2', 'T1'), 'pCox.lin7')$X
  expect_equal(ncol(X3), 1 + 7*3 + 6)
  fit = suppressWarnings(causalAIPWtrunc(d, covars = c('Z1', 'Z2'), time_interest = c(1.5, 2),
          time1_interest = 1.5, PS_model = 'logit', trunc_model = 'pCox.lin7',
          time_model = 'pCox.lin7', n_boot = 0))
  expect_true(all(is.finite(as.matrix(fit$est[, -1]))))
})

test_that("boot_freeze_tuning reuses the tuning of the original fit in the bootstrap", {
  set.seed(23)
  d = sim_data_trunc(n = 300)$dat
  # fit_hazard() with lambda_fix gives the fit at that penalty without CV
  fit_cv = suppressWarnings(fit_hazard(d, d$Q, d$X1, d$delta1, rep(1, nrow(d)),
                                       c('A', 'Z1', 'Z2'), 'pCox'))
  expect_true(is.finite(fit_cv$lambda))
  fit_fix = suppressWarnings(fit_hazard(d, d$Q, d$X1, d$delta1, rep(1, nrow(d)),
                                        c('A', 'Z1', 'Z2'), 'pCox', lambda_fix = fit_cv$lambda))
  expect_equal(fit_fix$lambda, fit_cv$lambda)
  # close but not equal: at the top of its path, glmnet reports the ridge coefficients
  # of the penalized columns as 0, while the refit gives the ridge solution there
  expect_equal(fit_fix$beta, fit_cv$beta, tolerance = 0.05)
  expect_true(is.na(fit_hazard(d, d$Q, d$X1, d$delta1, rep(1, nrow(d)),
                               c('A', 'Z1', 'Z2'), 'Cox')$lambda))
  # the point estimate is unchanged, and cv.glmnet runs only on the original sample
  rec = new.env(); rec$n = 0
  trace(glmnet::cv.glmnet, bquote(assign('n', get('n', envir = .(rec)) + 1, envir = .(rec))),
        print = FALSE, where = asNamespace('glmnet'))
  on.exit(untrace(glmnet::cv.glmnet, where = asNamespace('glmnet')), add = TRUE)
  run = function(freeze) suppressWarnings(causalAIPWtrunc(
    d, covars = c('Z1', 'Z2'), time_interest = 2, time1_interest = 1.5,
    PS_model = 'logit', trunc_model = 'pCox', time_model = 'pCox',
    n_boot = 2, boot_raw = TRUE, seed = 5, boot_freeze_tuning = freeze))
  a = run(FALSE); n_a = rec$n; rec$n = 0
  b = run(TRUE); n_b = rec$n
  expect_equal(a$est, b$est)
  # 4 pCox fits (G, Lambda1, Lambda2, Lambda3) in each of the 5 folds
  expect_equal(n_b, 20)
  expect_equal(n_a, 60)
  expect_true(all(is.finite(as.matrix(b$est_se[, -(1:2)]))))
  expect_error(run('yes'), 'boot_freeze_tuning should be TRUE or FALSE')
})

test_that('CDF_direct_trunc matches a brute-force evaluation of its formula', {
  set.seed(11)
  n = 6; m = 8
  grid = seq_len(m)
  data = data.frame(Q = c(1, 2, 1, 3, 1, 2), X1 = c(3, 4, 6, 5, 2, 7),
                    X2 = c(5, 4, 8, 7, 2, 7), delta1 = c(1, 0, 1, 1, 0, 1),
                    delta2 = c(1, 1, 0, 1, 0, 0), A = c(1, 1, 0, 1, 1, 0))
  data$Delta = data$delta1 + (1 - data$delta1)*data$delta2
  cum = function(lo, hi) row_cumsum(matrix(runif(n*m, lo, hi), n))
  time_interest = c(4.5, 7)
  time1_interest = c(3, 5)
  nuisance = list(PS = runif(n, 0.3, 0.7),
                  G = t(apply(matrix(runif(n*m, 0.3, 1), n), 1, sort)),
                  Lambda1 = list(cum(0, 0.1), cum(0, 0.1)),
                  Lambda2 = list(cum(0, 0.05), cum(0, 0.05)),
                  lp3 = list(matrix(rnorm(n*m, 0, 0.3), n), matrix(rnorm(n*m, 0, 0.3), n)),
                  B3 = matrix(cumsum(runif(m, 0, 0.3)), n, m, byrow = T),
                  S_D_X1 = runif(n, 0.6, 1),
                  S_D_X3tilde_t2 = matrix(runif(n*2, 0.5, 1), n, 2))
  S_min = 0.05; G_min = 0.01
  out = CDF_direct_trunc(data, grid, nuisance, a = 1, time_interest, time1_interest,
                          weights = rep(1, n), S_min = S_min, G_min = G_min)

  S1 = exp(-nuisance$Lambda1[[2]] - nuisance$Lambda2[[2]])
  S_obs = exp(-nuisance$Lambda1[[1]] - nuisance$Lambda2[[1]])
  S_obs[data$A == 1, ] = S1[data$A == 1, ]
  for (l1 in seq_along(time1_interest)) for (l2 in seq_along(time_interest)){
    t2 = time_interest[l2]
    t1 = min(time1_interest[l1], t2)
    num = den = 0
    for (i in 1:n){
      # K(s | 1, Z_i) = sum_{u <= s} S(u-) dLambda1(u) [1 - exp{-Lambda3(t2 | u)}]
      K = function(s) sum(map_dbl(grid[grid <= min(s, t1)], function(u){
        S_minus = if (u > 1) S1[i, u - 1] else 1
        dL1 = nuisance$Lambda1[[2]][i, u] - if (u > 1) nuisance$Lambda1[[2]][i, u - 1] else 0
        B3_t2 = nuisance$B3[i, max(grid[grid <= t2])]
        S_minus*dL1*(1 - exp(-(B3_t2 - nuisance$B3[i, u])*exp(nuisance$lp3[[2]][i, u])))
      }))
      S = function(v) max(S_obs[i, v], S_min)
      G = function(v) max(nuisance$G[i, v], G_min)
      dG = function(v) nuisance$G[i, v] - if (v > 1) nuisance$G[i, v - 1] else 0
      v_seq = grid[grid >= data$Q[i] & grid < data$X1[i]]
      m2 = (1 - S_obs[i, data$Q[i]])/(S(data$Q[i])*G(data$Q[i])) -
        sum(map_dbl(v_seq, ~(1 - S_obs[i, .x])*dG(.x)/(S(.x)*G(.x)^2)))
      m5 = K(data$Q[i])/(S(data$Q[i])*G(data$Q[i])) -
        sum(map_dbl(v_seq, ~K(.x)*dG(.x)/(S(.x)*G(.x)^2)))
      early = data$delta1[i] == 1 && data$X1[i] <= t1
      phi = early*data$delta2[i]*(data$X1[i] < data$X2[i] && data$X2[i] <= t2)
      Delta_c = data$Delta[i]*(1 - early*(1 - data$delta2[i])*(data$X2[i] <= t2))
      w = Delta_c/(if (early) nuisance$S_D_X3tilde_t2[i, l2] else nuisance$S_D_X1[i])
      I = data$A[i]/nuisance$PS[i]
      Wc = 1/G(data$X1[i]) + m2
      num = num + w*(I*(phi/G(data$X1[i]) + m5) + (1 - I)*K(t1)*Wc)
      den = den + w*Wc
    }
    expect_equal(out$AIPW[[l1]][l2], num/den)
  }
})

test_that('causalAIPWtrunc returns the direct CDF estimates', {
  set.seed(12)
  dat = sim_data_trunc(n = 300)$dat
  fit = causalAIPWtrunc_dev(dat, covars = c('Z1', 'Z2'), estimand = c('CDF', 'CDF_direct'),
                            time_interest = c(2, 3), time1_interest = c(1.5, 2.5),
                            add_IPW = T, add_naive_est = T, n_boot = 0)
  direct = as.matrix(fit$est[fit$est$method != 'naive', grep('CDF_direct', names(fit$est))])
  expect_equal(ncol(direct), 4)
  expect_true(all(direct >= 0 & direct <= 1))
  expect_true(all(is.na(fit$est[fit$est$method == 'naive', grep('CDF_direct', names(fit$est))])))
  # the data are Markov, so the direct and plug-in AIPW estimates are close
  aipw = fit$est[fit$est$method == 'AIPWtrunc', ]
  expect_lt(max(abs(aipw$est_CDF_direct_0.T1.1 - aipw$est_CDF_0.T1.1)), 0.1)
  # the bootstrap runs with the direct estimates
  fit_boot = causalAIPWtrunc_dev(dat, covars = c('Z1', 'Z2'), estimand = 'CDF_direct',
                                 time_interest = 3, time1_interest = 2, n_boot = 3, seed = 1)
  expect_true(all(is.finite(fit_boot$est_se$lower)))
  # the exported version does not offer the direct estimator, and otherwise gives the
  # same results as the development version, with its own call
  expect_error(causalAIPWtrunc(dat, covars = c('Z1', 'Z2'), estimand = 'CDF_direct',
                               time_interest = 3, time1_interest = 2, n_boot = 0),
               'should be one or some of the following: all, CIF1, CIF2, CDF, CIF3_conditional$')
  expect_identical(formals(causalAIPWtrunc), formals(causalAIPWtrunc_dev))
  fit_pub = causalAIPWtrunc(dat, covars = c('Z1', 'Z2'), time_interest = c(2, 3),
                            time1_interest = 1.5, n_boot = 3, seed = 2)
  fit_dev = causalAIPWtrunc_dev(dat, covars = c('Z1', 'Z2'), time_interest = c(2, 3),
                                time1_interest = 1.5, n_boot = 3, seed = 2)
  expect_equal(fit_pub$est, fit_dev$est)
  expect_equal(fit_pub$est_se, fit_dev$est_se)
  expect_equal(as.character(fit_pub$call[[1]]), 'causalAIPWtrunc')
})
