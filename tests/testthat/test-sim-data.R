# sim_data() and sim_data_trunc() share gen_potential_times(). These tests check that a
# given seed reproduces the data stored in fixtures/sim_reference.rds, so that
# simulation results remain reproducible.

ref = readRDS(test_path('fixtures', 'sim_reference.rds'))
gen = function(seed, f, ...) { set.seed(seed); f(...) }

test_that('sim_data reproduces the reference data', {
  expect_identical(gen(1, sim_data, n = 200), ref$sim_default)
  # settings of the simulations in the censoring paper
  expect_identical(gen(2, sim_data, n = 200,
                       alpha = c(0, 1.5, -1.5), gamma = c(-2.5, 1, 1, 0.5),
                       Lambda0_0 = function(t) 0.2*t, Lambda0_inv_0 = function(a) 5*a,
                       Lambda0_1 = function(t) 0.3*t, Lambda0_inv_1 = function(a) 1/0.3*a,
                       k2 = c(0.9, 0.9)),
                   ref$sim_paper)
  expect_identical(gen(3, sim_data, n = 200, k2 = c(1, 2), k3 = c(1, 1.5)), ref$sim_k3)
})

test_that('sim_data_trunc reproduces the reference data', {
  expect_identical(gen(4, sim_data_trunc, n = 150), ref$trunc_default)
  expect_identical(gen(5, sim_data_trunc, n = 150, Q_model = 'reverse_PH_point_mass'),
                   ref$trunc_pm)
  expect_identical(gen(6, sim_data_trunc, n = 150, Z_bound = 1, T_min = 0.5),
                   ref$trunc_bound)
})

test_that('gen_potential_times follows the illness-death construction', {
  U1 = c(0.2, 0.5, 0.9)
  U2 = c(0.3, 0.6, 0.1)
  L0 = list(function(t) 0.2*t, function(t) 0.3*t)
  L0_inv = list(function(u) u/0.2, function(u) u/0.3)
  no_ill = c(TRUE, FALSE, TRUE)
  out = gen_potential_times(U1, U2, no_ill, L0, L0_inv, k2 = c(1, 1), k3 = c(1, 1))
  # no illness: T1 = Inf, T2 driven by U1
  expect_equal(out[[1]]$T1[c(1, 3)], c(Inf, Inf))
  expect_equal(out[[1]]$T2[1], -log(0.2)/2/0.2)
  # illness: T1 driven by U1, T2 - T1 ~ Exp(lambda_0 k3) given T1 (Markov)
  expect_equal(out[[2]]$T1[2], -log(0.5)/2/0.3)
  expect_equal(out[[2]]$T2[2] - out[[2]]$T1[2], -log(0.6)/0.3)
  # k2 sets the divisor of the first event time and k3 the scale of T2 - T1
  out_k = gen_potential_times(U1, U2, no_ill, L0, L0_inv, k2 = c(0.9, 0.9), k3 = c(1, 2))
  expect_equal(out_k[[1]]$T2[1], -log(0.2)/1.9/0.2)
  expect_equal(out_k[[2]]$T2[2] - out_k[[2]]$T1[2], -log(0.6)/2/0.3)
  # T_min shifts both event times
  out_s = gen_potential_times(U1, U2, no_ill, L0, L0_inv, T_min = 1)
  expect_equal(out_s[[1]]$T2[1], 1 - log(0.2)/2/0.2)
  expect_equal(out_s[[1]]$T1[2], 1 - log(0.5)/2/0.2)
  # one indicator vector is shared by both arms; a list gives one per arm
  expect_identical(is.infinite(out[[2]]$T1), no_ill)
  out_list = gen_potential_times(U1, U2, list(no_ill, !no_ill), L0, L0_inv)
  expect_identical(is.infinite(out_list[[2]]$T1), !no_ill)
})
