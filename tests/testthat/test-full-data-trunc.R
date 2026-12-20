test_that("full_data_est_trunc matches hand calculations", {
  # arm 0: two subjects with the non-terminal event, two without
  # arm 1: no non-terminal events
  full = data.frame(T1_0 = c(1, 2, Inf, Inf), T2_0 = c(3, 2.5, 1.5, 4),
                    T1_1 = Inf, T2_1 = c(1, 2, 3, 4))
  est = full_data_est_trunc(full, estimand = c('all', 'CIF3_conditional'),
                            time_interest = c(1, 2, 3), time1_interest = 1.5,
                            add_contrast = TRUE)

  expect_equal(est$time, c(1, 2, 3))
  expect_equal(est$est_CIF1_0, c(0.25, 0.5, 0.5))
  expect_equal(est$est_CIF2_0, c(0, 0.25, 0.25))
  expect_equal(est$est_CIF1_1, c(0, 0, 0))
  expect_equal(est$est_CIF2_1, c(0.25, 0.5, 0.75))
  # Lambda3 jumps 1/2 at u = 2.5 (both at risk) and 1/1 at u = 3
  expect_equal(est$est_CIF3_conditional_0, c(0, 0, 1 - exp(-1.5)))
  expect_equal(est$est_CIF3_conditional_1, c(0, 0, 0))
  # joint CDF(1.5, t2): only T1 = 1 <= min(1.5, t2), with weight 1/N = 1/4 and
  # 1 - exp{Lambda3(1) - Lambda3(t2)} = 0, 0, 1 - exp(-1.5) at t2 = 1, 2, 3
  expect_equal(est$est_CDF_0, c(0, 0, (1 - exp(-1.5))/4))
  expect_equal(est$est_CDF_1, c(0, 0, 0))
  expect_equal(est$est_CIF2_diff, est$est_CIF2_1 - est$est_CIF2_0)
})

test_that("full_data_est_trunc has the same columns as causalAIPWtrunc estimates", {
  full = data.frame(T1_0 = c(1, 2, Inf, Inf), T2_0 = c(3, 2.5, 1.5, 4),
                    T1_1 = c(0.5, Inf, 2, Inf), T2_1 = c(1, 2, 3, 4))
  time_interest = c(1, 2, 3)
  time1_interest = c(0.5, 1.5)
  dL = matrix(0.1, 4, 3)
  for (contrast in c(FALSE, TRUE)){
    for (estimand in list('all', c('all', 'CIF3_conditional'))){
      ref = CIF_from_dLambda(list(dL, dL), c(0.5, 1, 2, 3), time_interest, time1_interest,
                             estimand, contrast)
      est = full_data_est_trunc(full, estimand = estimand, time_interest = time_interest,
                                time1_interest = time1_interest, add_contrast = contrast)
      expect_equal(names(est), names(ref))
    }
  }
  est = full_data_est_trunc(full, estimand = 'CIF2', time_interest = time_interest,
                            name = 'full data')
  expect_equal(names(est), c('method', 'time', 'est_CIF2_0', 'est_CIF2_1'))
  expect_error(full_data_est_trunc(full, time_interest = 1), 'time1_interest')
  expect_error(full_data_est_trunc(full, estimand = 'CIF4', time_interest = 1), 'estimand')
  expect_error(full_data_est_trunc(full[, -1], estimand = 'CIF1', time_interest = 1),
               'not found')
})

test_that("sim_data_trunc returns the full data that generated the observed data", {
  set.seed(1)
  sim = sim_data_trunc(n = 200)
  dat = sim$dat
  full = sim$dat_full

  expect_named(sim, c('dat', 'dat_full', 'prop_truncated'))
  expect_equal(nrow(dat), 200)
  expect_true(sim$prop_truncated > 0 && sim$prop_truncated < 1)
  expect_equal(sum(full$observed), 200)
  expect_true(full$observed[nrow(full)])
  obs = full[full$observed, ]
  expect_equal(obs$id, dat$id)
  expect_equal(obs$Q, dat$Q)
  expect_equal(obs$A, dat$A)
  expect_equal(obs$Z1, dat$Z1)
  # factual outcomes of the observed subjects agree with the observed times
  T1 = ifelse(obs$A == 1, obs$T1_1, obs$T1_0)
  T2 = ifelse(obs$A == 1, obs$T2_1, obs$T2_0)
  expect_true(all(dat$X1 <= pmin(T1, T2) + 1e-12))
  expect_true(all(obs$Q < pmin(T1, T2)))
})

test_that("full data estimates are close to the true values of sim_data_trunc", {
  # closed form, for the default Lambda_0^a(t) = 0.2 t and 0.3 t and shift T_min:
  #   CIF1^a(t) = CIF2^a(t) = [1 - exp{-2 Lambda_0^a(t - T_min)}]/2,
  #   CIF3_conditional^a(t | t1) = 1 - exp{Lambda_0^a(t1 - T_min) - Lambda_0^a(t - T_min)},
  #     t > t1,
  #   joint CDF^a(t1, t2) = [1 - exp{-2 L(m)}]/2 - exp{-L(t2)} [1 - exp{-L(m)}],
  #     with L(t) = Lambda_0^a(t - T_min) (0 for t < T_min) and m = min(t1, t2),
  #     from integrating exp{-2 L(u)} dL(u) [1 - exp{L(u) - L(t2)}] over u <= m
  L0 = list(function(t) 0.2*t, function(t) 0.3*t)
  time_interest = c(1.5, 2, 3)
  t1 = 1.5
  # T_min = 1 for the uniform baseline and 0 for the point mass (the defaults); the
  # truth does not depend on Z_bound
  for (design in list(list(Q_model = 'reverse_PH_uniform', T_min = 1, Z_bound = Inf),
                      list(Q_model = 'reverse_PH_point_mass', T_min = 0, Z_bound = Inf),
                      list(Q_model = 'reverse_PH_uniform', T_min = 1, Z_bound = 1))){
    set.seed(2026)
    # 2e5 retained subjects: the Monte Carlo error is about 0.001 for CIF1 and CIF2
    sim = sim_data_trunc(n = 2e5, Q_model = design$Q_model, Z_bound = design$Z_bound)
    est = full_data_est_trunc(sim$dat_full, estimand = c('all', 'CIF3_conditional'),
                              time_interest = time_interest, time1_interest = t1)
    for (a in 0:1){
      L0a = function(t) L0[[a + 1]](pmax(t - design$T_min, 0))
      truth12 = (1 - exp(-2*L0a(time_interest)))/2
      truth3c = ifelse(time_interest <= t1, 0, 1 - exp(L0a(t1) - L0a(time_interest)))
      m = pmin(t1, time_interest)
      truth3 = (1 - exp(-2*L0a(m)))/2 - exp(-L0a(time_interest))*(1 - exp(-L0a(m)))
      # absolute differences (the tolerance of expect_equal() is relative)
      expect_lt(max(abs(est[[paste0('est_CIF1_', a)]] - truth12)), 0.01)
      expect_lt(max(abs(est[[paste0('est_CIF2_', a)]] - truth12)), 0.01)
      expect_lt(max(abs(est[[paste0('est_CIF3_conditional_', a)]] - truth3c)), 0.01)
      expect_equal(est[[paste0('est_CIF3_conditional_', a)]][1], 0)
      expect_lt(max(abs(est[[paste0('est_CDF_', a)]] - truth3)), 0.01)
    }
  }
})

test_that("full_data_est_trunc computes the direct joint CDF without the Markov assumption", {
  full = data.frame(T1_0 = c(1, 2, Inf, Inf), T2_0 = c(3, 2.5, 1.5, 4),
                    T1_1 = Inf, T2_1 = c(1, 2, 3, 4))
  est = full_data_est_trunc_dev(full, estimand = 'CDF_direct', time_interest = c(1, 2, 3),
                                time1_interest = c(1.5, 5))
  # 1(T1 <= min(t1, t2), T1 < T2 <= t2): only the first subject, at t2 = 3, for t1 = 1.5,
  # and also the second subject (T1 = 2, T2 = 2.5) at t2 = 3 for t1 = 5
  expect_equal(est$est_CDF_direct_0.T1.1, c(0, 0, 0.25))
  expect_equal(est$est_CDF_direct_0.T1.2, c(0, 0, 0.5))
  expect_equal(est$est_CDF_direct_1.T1.1, c(0, 0, 0))
  # the exported version does not offer the direct estimator
  expect_error(full_data_est_trunc(full, estimand = 'CDF_direct', time_interest = 3,
                                   time1_interest = 1.5),
               'should be one or some of the following: all, CIF1, CIF2, CDF, CIF3_conditional$')
  expect_identical(formals(full_data_est_trunc), formals(full_data_est_trunc_dev))
})
