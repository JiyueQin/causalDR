################################################################################
# Nuisance estimation for left-truncated semi-competing risks data (AIPW-trunc).
#
# Data: all functions work on cleaned data with columns
#   Q, X1, X2, delta1, delta2, A, Z1, ..., Zp, Delta, status
# where Delta = delta1 + (1 - delta1)*delta2 indicates that T = min(T1, T2) is
# observed, and status = 0 (censored), 1 (non-terminal event) or 2 (terminal event
# without the non-terminal event) is the event type at X1.
#
# Nuisance parameters (all for the population before truncation, i.e., the starred
# variables in the paper):
#   Lambda_j(t | a, Z)   cumulative transition rates, j = 1, 2, 3
#   G(t | A, Z)          P(Q <= t | A, Z), distribution function of the truncation time
#   S_D(t | A)           P(D > t | A), survival function of the residual censoring time
#                        D = C - Q; evaluated as the left limit P(D >= t | A)
#   pi(Z)                P(A = 1 | Z), propensity score
#
# Naming conventions:
#   dat_train    data used to fit a nuisance model
#   dat_predict  data at which a fitted model is evaluated, with n_pred rows
#   weights      observation (e.g., bootstrap) weights of the rows of dat_train
#   *_fit        a fitted nuisance model, e.g., S_D_fit for S_D and G_fit for G
#   fit_*        fits a nuisance model and returns *_fit
#   predict_*    returns a time-free quantity, one value per row of dat_predict,
#                e.g., the linear predictor or pi(Z)
#   eval_*       evaluates an estimated function of time, e.g., S_D or G, at given
#                time points
#   grid         sorted unique values of (Q, X1, X2) in the full data, of length m
#   Arm-specific quantities are lists over a = 0, 1, where element a + 1 is for arm a.
#   Time-varying quantities are n_pred x m matrices, with rows for the subjects in
#   dat_predict and columns for the time points in grid.
################################################################################


#' Evaluate a cumulative step function
#'
#' Evaluates the right-continuous step function that starts at 0 and jumps by
#' `jump_size[j]` at `jump_time[j]`.
#'
#' @param jump_time Numeric vector of jump times, sorted increasingly.
#' @param jump_size Numeric vector of jump sizes, of the same length as `jump_time`.
#' @param t_eval Numeric vector of time points at which to evaluate the function.
#' @return A numeric vector of the same length as `t_eval`, with
#'   `sum_{j: jump_time[j] <= t} jump_size[j]` for each `t` in `t_eval`.
#' @noRd
cum_step = function(jump_time, jump_size, t_eval){
  c(0, cumsum(jump_size))[findInterval(t_eval, jump_time) + 1]
}


#' Cumulative sums along the rows of a matrix
#'
#' @param M Numeric matrix.
#' @return A numeric matrix of the same dimension as `M`, whose `(i, j)` entry is
#'   `sum(M[i, 1:j])`.
#' @noRd
row_cumsum = function(M){
  if (ncol(M) == 1) return(M)
  t(apply(M, 1, cumsum))
}


#' Jumps along the rows of a matrix of cumulative quantities
#'
#' The inverse of `row_cumsum()`; the first column is the jump from 0.
#'
#' @param M Numeric matrix whose rows are cumulative quantities on a grid.
#' @return A numeric matrix of the same dimension as `M`, whose `(i, j)` entry is
#'   `M[i, j] - M[i, j - 1]`, with `M[i, 0] = 0`.
#' @noRd
row_jump = function(M){
  M - cbind(0, M[, -ncol(M), drop = F])
}


#' Weighted Breslow estimator for (start, stop] data
#'
#' Estimates the baseline cumulative hazard of a Cox model, where the risk set at
#' time `s` is `{start < s <= stop}`. The jump at each event time `t` is the
#' weighted number of events at `t` divided by the sum of `weights*exp(lp)` over
#' the risk set at `t`.
#'
#' `glmnet` returns only the coefficients of the penalized Cox model, so the
#' baseline cumulative hazard is computed here by plugging in its linear
#' predictors. The same function is used for the unpenalized Cox model, so both
#' models give the baseline hazard in the same form, uncentered (at `lp = 0`) and
#' consistent with `predict_lp()`.
#'
#' @param start Numeric vector of entry times; a subject is not at risk at or before
#'   its entry time.
#' @param stop Numeric vector of exit times, i.e., event or censoring times, of the
#'   same length as `start`, with `start < stop`.
#' @param event Numeric (0/1) vector, the event indicator at `stop`, of the same
#'   length as `start`.
#' @param lp Numeric vector of uncentered linear predictors of the Cox model, of the
#'   same length as `start`.
#' @param weights Nonnegative numeric vector of observation weights, of the same
#'   length as `start`; events with zero weight are ignored.
#' @return A list with two numeric vectors of the same length: the sorted distinct
#'   event times (`time`) and the jumps of the baseline cumulative hazard at these
#'   times (`jump`).
#' @noRd
breslow = function(start, stop, event, lp, weights){
  risk_score = weights*exp(lp)
  is_event = event == 1 & weights > 0
  time = sort(unique(stop[is_event]))
  # weighted number of events at each time; match() compares the times exactly,
  # whereas factor() would compare them as 15-digit strings and fail for times that
  # differ only beyond that, as on the reversed time scale of fit_G()
  n_event = as.vector(rowsum(weights[is_event], match(stop[is_event], time)))
  # sum of risk_score over {v >= s} for each s, with v = start or stop
  sum_at_or_after = function(v, s){
    o = order(v)
    suffix = c(rev(cumsum(rev(risk_score[o]))), 0)
    suffix[findInterval(s, v[o], left.open = T) + 1]
  }
  # risk set at s: start < s <= stop, i.e. {stop >= s} minus {start >= s}
  at_risk = sum_at_or_after(stop, time) - sum_at_or_after(start, time)
  list(time = time, jump = ifelse(at_risk > 0, n_event/at_risk, 0))
}


# the penalized Cox models (glmnet), see make_design() and pcox_penalty_factor(); a
# function, not a constant, so that 0.make_src_trunc.R (which bundles functions) finds it
pcox_models = function() c('pCox', 'pCox.int', 'pCox.int2', 'pCox.int3', 'pCox.int5', 'pCox.lin7',
                           'pCox.cross5', 'pCox.int5.def', 'pCox.cross5.def')


#' Design matrix for the hazard models
#'
#' For `model = 'pCox'`, every variable other than `A` with more than 5 unique values
#' is expanded by natural splines with 3 degrees of freedom. For `model = 'pCox.int'`,
#' as in the simulations of Wang et al. (2025), such variables are expanded by natural
#' splines with 7 degrees of freedom, and the squares of the spline columns and the
#' pairwise products of the main columns are added (e.g., 134 columns for `A`, `Z1`,
#' `Z2` and 274 with `T1` added). `model = 'pCox.int2'` and `'pCox.int3'` build the
#' columns in the same way, with splines with 5 degrees of freedom (76 columns for
#' `A`, `Z1`, `Z2` and 151 with `T1`), and differ from `'pCox.int'` and from each
#' other in the penalty (see `pcox_penalty_factor()`). `model = 'pCox.int5'` has the
#' same columns as `'pCox.int2'` (splines with 5 degrees of freedom) under the single
#' penalty of `'pCox.int'`, i.e., `'pCox.int'` with 5 in place of 7 degrees of
#' freedom. `model = 'pCox.lin7'` has
#' splines with 7 degrees of freedom and, as basic interactions, the products of the
#' variables themselves for each pair of variables (`A:Z1`, `A:Z2`, `Z1:Z2`, and
#' `A:T1`, `Z1:T1`, `Z2:T1` with `T1`; 18 columns for `A`, `Z1`, `Z2` and 28 with
#' `T1`), under the single penalty of `'pCox'`. `model = 'pCox.cross5'` has splines
#' with 5 degrees of freedom and the products of the main columns of each pair of
#' different variables (pairwise tensor-product interactions of the spline bases),
#' without the squares and the products within a variable of `'pCox.int5'` (46
#' columns for `A`, `Z1`, `Z2` and 106 with `T1`), under the single penalty of
#' `'pCox'`. `model = 'pCox.int5.def'` has the columns of `'pCox.int5'` (76 for `A`,
#' `Z1`, `Z2` and 151 with `T1`); it differs from `'pCox.int5'` only in the
#' cross-validation of the penalty, which uses the defaults of `cv.glmnet()` (see
#' `fit_hazard()`). `model = 'pCox.cross5.def'` is `'pCox.cross5'` with the cross-validation of `'pCox.int5.def'`. For `model = 'Cox.quad'`,
#' a misspecified model for simulations, every variable other than `A` and `T1` enters
#' as its square in place of the variable itself. Otherwise each variable enters
#' linearly. The spline knots are returned, so that the same basis can be applied to
#' new data at prediction time.
#'
#' @param dat Data frame containing the variables in `vars`.
#' @param vars Character vector of covariate names.
#' @param model Character scalar, `'Cox'`, `'Cox.quad'` or one of `pcox_models()`.
#' @param basis Named list over `vars` from a previous call on the training data,
#'   used for prediction; each element is `NULL` (linear term) or a list with the
#'   numeric vectors `knots` and `Boundary.knots`. If `NULL`, the basis is computed
#'   from `dat`.
#' @return A list with
#'   * `X`: numeric design matrix with one row per row of `dat`, whose attribute
#'     `'var'` (character vector) gives the variable of each column and whose
#'     attribute `'main'` (logical vector) is `TRUE` for the main columns, i.e., the
#'     columns of each variable, and `FALSE` for the added squares and products;
#'   * `basis`: the named list of spline bases, in the form of the argument `basis`.
#' @noRd
make_design = function(dat, vars, model, basis = NULL){
  if (is.null(basis)) {
    basis = map(vars, function(v){
      x = dat[[v]]
      if (model %in% pcox_models() && v != 'A' && length(unique(x)) > 5) {
        b = splines::ns(x, df = c(pCox = 3, pCox.int = 7, pCox.int2 = 5, pCox.int3 = 5,
                                  pCox.int5 = 5, pCox.lin7 = 7, pCox.cross5 = 5,
                                  pCox.int5.def = 5, pCox.cross5.def = 5)[[model]])
        list(knots = attr(b, 'knots'), Boundary.knots = attr(b, 'Boundary.knots'))
      } else NULL
    })
    names(basis) = vars
  }
  X_ls = map(vars, function(v){
    x = dat[[v]]
    # misspecified model: the square of the covariate in place of the covariate
    if (model == 'Cox.quad' && !v %in% c('A', 'T1')) {
      out = matrix(x^2, ncol = 1)
      colnames(out) = paste0(v, '_sq')
      return(out)
    }
    if (is.null(basis[[v]])) {
      out = matrix(x, ncol = 1)
    } else {
      out = splines::ns(x, knots = basis[[v]]$knots,
                        Boundary.knots = basis[[v]]$Boundary.knots)
      out = matrix(out, nrow = length(x))
    }
    colnames(out) = if (ncol(out) == 1) v else paste0(v, '_ns', 1:ncol(out))
    out
  })
  X = do.call(cbind, X_ls)
  var = unlist(map2(vars, X_ls, ~rep(.x, ncol(.y))))
  main = rep(TRUE, ncol(X))
  if (model %in% c('pCox.int', 'pCox.int2', 'pCox.int3', 'pCox.int5', 'pCox.cross5',
                   'pCox.int5.def', 'pCox.cross5.def')) {
    # as in Wang et al. (2025): besides the main terms, the squares of the spline
    # columns and the pairwise products of all main columns except those between
    # two columns of the same linear variable (i.e., spline x spline, including
    # within a variable; spline x linear; linear x linear across variables).
    # 'pCox.cross5' and 'pCox.cross5.def': only the products of main columns of two different variables
    # (no squares and no products within a variable), i.e., pairwise tensor-product
    # interactions of the spline bases
    is_spline = !map_lgl(basis, is.null)[var]
    pairs = utils::combn(ncol(X), 2)
    keep = if (model %in% c('pCox.cross5', 'pCox.cross5.def')) {
      var[pairs[1, ]] != var[pairs[2, ]]
    } else {
      is_spline[pairs[1, ]] | is_spline[pairs[2, ]] | var[pairs[1, ]] != var[pairs[2, ]]
    }
    pairs = pairs[, keep, drop = F]
    sq = if (model %in% c('pCox.cross5', 'pCox.cross5.def')) integer(0) else which(is_spline)
    X_int = cbind(X[, sq, drop = F]^2, X[, pairs[1, ], drop = F]*X[, pairs[2, ], drop = F])
    # (sprintf, not paste0, which would give '^2' for no squares)
    colnames(X_int) = c(sprintf('%s^2', colnames(X)[sq]),
                        paste0(colnames(X)[pairs[1, ]], ':', colnames(X)[pairs[2, ]]))
    var_int = c(var[sq], ifelse(var[pairs[1, ]] == var[pairs[2, ]], var[pairs[1, ]],
                                paste0(var[pairs[1, ]], ':', var[pairs[2, ]])))
    X = cbind(X, X_int)
    var = c(var, var_int)
    main = c(main, rep(FALSE, ncol(X_int)))
  }
  if (model == 'pCox.lin7' && length(vars) > 1) {
    # basic interactions: the products of the variables themselves (not of their
    # spline columns), one per pair of different variables, e.g., A:Z1, A:Z2, Z1:Z2,
    # and A:T1, Z1:T1, Z2:T1 in the model of Lambda3
    pairs = utils::combn(length(vars), 2)
    X_int = sapply(seq_len(ncol(pairs)),
                   function(j) dat[[vars[pairs[1, j]]]]*dat[[vars[pairs[2, j]]]])
    X_int = matrix(X_int, nrow = nrow(dat))
    var_int = paste0(vars[pairs[1, ]], ':', vars[pairs[2, ]])
    colnames(X_int) = var_int
    X = cbind(X, X_int)
    var = c(var, var_int)
    main = c(main, rep(FALSE, ncol(X_int)))
  }
  attr(X, 'var') = var
  attr(X, 'main') = main
  list(X = X, basis = basis)
}


#' Penalty factors of the penalized Cox models
#'
#' L2 penalty factors of the columns of a design matrix from `make_design()`, passed
#' to `glmnet` (0 = unpenalized, 1 = the penalty lambda chosen by cross-validation).
#' In all models the treatment (main term) is unpenalized. For `'pCox'`, `'pCox.int'`,
#' `'pCox.int5'`, `'pCox.lin7'`, `'pCox.cross5'`, `'pCox.int5.def'` and `'pCox.cross5.def'`, all other columns
#' have factor 1. With a single penalty on all
#' columns of `'pCox.int'`, cross-validation chooses a lambda that controls the many
#' squares and products and thereby also shrinks the main effects toward zero (in
#' simulations, the fitted linear predictor of `G` kept about 60-75% of the true one).
#' Hence the main (spline) columns of the baseline covariates have factor 0 in
#' `'pCox.int2'` and 0.001 in `'pCox.int3'`, while the spline columns of `T1` (in the
#' model of `Lambda3`) and all squares and products have factor 1. With factor 0,
#' glmnet must fit the unpenalized main columns alone at the start of its path,
#' which in some samples does not converge (see `fit_hazard()`); the small factor of
#' `'pCox.int3'` avoids this at the cost of a little shrinkage.
#'
#' @param X Numeric design matrix from `make_design()`, with attributes `'var'` and
#'   `'main'`.
#' @param model Character scalar, one of `pcox_models()`.
#' @return A numeric vector of penalty factors, one per column of `X`.
#' @noRd
pcox_penalty_factor = function(X, model){
  main_factor = c(pCox.int2 = 0, pCox.int3 = 0.001)
  if (model %in% names(main_factor)) {
    return(ifelse(attr(X, 'var') == 'A', 0,
                  ifelse(attr(X, 'main') & attr(X, 'var') != 'T1', main_factor[[model]], 1)))
  }
  ifelse(attr(X, 'var') == 'A', 0, 1)
}


#' Fit a (penalized) Cox model to (start, stop] data
#'
#' Fits a Cox model (`model = 'Cox'`), a Cox model with the squared covariates
#' (`model = 'Cox.quad'`, misspecified, for simulations), or an L2-penalized Cox model
#' with spline terms (`model = 'pCox'` or `'pCox.int'`, with the treatment unpenalized
#' and the penalty chosen by 5-fold cross-validation), and obtains the Breslow baseline
#' cumulative hazard. `model = 'pCox.int2'` and `'pCox.int3'` have the columns of
#' `'pCox.int'` with 5 degrees of freedom, and a weaker penalty on the main columns of
#' the baseline covariates (factor 0 and 0.001, see `pcox_penalty_factor()`). For
#' `'pCox.int3'`, lambda is chosen on the lambda sequence of the standard penalty
#' (factor 1 on all columns except the treatment), since glmnet would otherwise raise
#' the top of its sequence in proportion to 1/0.001. A `'pCox.int2'` fit that fails is
#' refitted with `'pCox.int3'`, and a failing `'pCox.int3'` fit with `'pCox.int'`, with
#' a warning. Rows with zero weight are dropped.
#'
#' @param dat_train Data frame containing the variables in `vars`.
#' @param start Numeric vector of entry times, one per row of `dat_train`.
#' @param stop Numeric vector of exit times, i.e., event or censoring times, one per
#'   row of `dat_train`, with `start < stop`.
#' @param event Numeric (0/1) vector, the event indicator at `stop`, one per row of
#'   `dat_train`.
#' @param weights Nonnegative numeric vector of observation weights, one per row of
#'   `dat_train`.
#' @param vars Character vector of covariate names.
#' @param model Character scalar, `'Cox'`, `'Cox.quad'`, `'pCox'`, `'pCox.int'`,
#'   `'pCox.int2'` or `'pCox.int3'`.
#' @return A list with
#'   * `beta`: named numeric vector of coefficients, one per column of the design
#'     matrix (`NA` coefficients from `coxph()` are set to 0);
#'   * `var`: character vector, the variable of each coefficient;
#'   * `basis`: the spline bases, see `make_design()`;
#'   * `vars`, `model`: the arguments of the same names (`model` is that of the
#'     returned fit, i.e., the fallback model after a fallback);
#'   * `base_cumhaz`: the Breslow baseline cumulative hazard, a list with numeric
#'     vectors `time` and `jump`, see `breslow()`;
#'   * `fallback`: logical, `TRUE` if the fit of `model` failed and was replaced.
#' @noRd
fit_hazard = function(dat_train, start, stop, event, weights, vars, model = 'Cox',
                      lambda_fix = NULL){
  keep = weights > 0
  dat_train = dat_train[keep, , drop = F]
  start = start[keep]; stop = stop[keep]; event = event[keep]; weights = weights[keep]
  design = make_design(dat_train, vars, model)
  X = design$X
  glmnet_warn = character(0)
  glmnet_err = NULL
  # the penalty of the fit: chosen by CV, or lambda_fix if given (NA for Cox)
  lambda_used = NA_real_
  fallback_to = c(pCox.int2 = 'pCox.int3', pCox.int3 = 'pCox.int')

  if (model %in% c('Cox', 'Cox.quad')) {
    fit = coxph(Surv(start, stop, event) ~ X, weights = weights, ties = 'breslow', timefix = F)
    beta = as.vector(fit$coefficients)
    beta[is.na(beta)] = 0
  }
  if (model %in% pcox_models()) {
    penalty_factor = pcox_penalty_factor(X, model)
    # a short lambda path keeps (start, stop] fits fast: nlambda = 20 values
    # (default 100), ending at lambda.min.ratio = 1e-3 times the largest (default
    # 1e-4 when n > p), which also stays away from the nearly unpenalized end.
    # Near the small-lambda end of the path, with spline terms the
    # partial likelihood can be flat in some directions, so glmnet may hit its
    # iteration limit and warn 'did not converge'. These lambdas are not selected
    # by CV, so the warning does not affect beta at lambda.min; since fit_hazard()
    # is called for every nuisance model, fold and bootstrap replicate, the
    # warning is muffled to avoid flooding the output. Only this warning is
    # muffled (withCallingHandlers, not suppressWarnings); all others are shown.
    # 'pCox.int3': with the small factor 0.001 on the main columns, glmnet would
    # raise the top of its lambda sequence (lambda_max scales with 1/factor), and
    # with it the whole sequence; the sequence of the standard penalty (factor 1 on
    # all columns except A, as in 'pCox.int') is used instead
    fit_glmnet = function(){
      muffle = function(cond){
        if (grepl('did not converge', conditionMessage(cond))) invokeRestart('muffleWarning')
        glmnet_warn <<- c(glmnet_warn, conditionMessage(cond))
      }
      # frozen tuning (boot_freeze_tuning in causalAIPWtrunc()): no CV, the penalty is
      # lambda_fix, reached by a short path from 1000 lambda_fix for warm starts
      if (!is.null(lambda_fix)) {
        path = lambda_fix*exp(seq(log(1000), 0, length.out = 20))
        fit_fix = withCallingHandlers(
          glmnet::glmnet(X, Surv(start, stop, event), family = 'cox', alpha = 0,
                         weights = weights, lambda = path,
                         penalty.factor = penalty_factor, cox.ties = 'breslow'),
          warning = muffle)
        lambda_used <<- lambda_fix
        return(as.vector(stats::coef(fit_fix, s = lambda_fix)))
      }
      lambda_seq = NULL
      if (model == 'pCox.int3') {
        lambda_seq = suppressWarnings(glmnet::glmnet(
          X, Surv(start, stop, event), family = 'cox', alpha = 0, weights = weights,
          nlambda = 20, lambda.min.ratio = 1e-3,
          penalty.factor = pcox_penalty_factor(X, 'pCox.int'), cox.ties = 'breslow'))$lambda
      }
      # in a bootstrap sample with boot_subject_folds (see causalAIPWtrunc()), the CV
      # folds are folds of subjects, so that the copies of a subject fall in the same
      # fold; otherwise cv.glmnet() forms the folds by row
      # 'pCox.int5.def' and 'pCox.cross5.def': the defaults of cv.glmnet() (10 folds, nlambda = 100 and the
      # default lambda.min.ratio, 1e-4 when n > p and 0.01 otherwise); the other
      # models use 5 folds and the short path below
      default_cv = model %in% c('pCox.int5.def', 'pCox.cross5.def')
      nfolds = if (default_cv) 10 else 5
      path_args = if (default_cv) list() else list(nlambda = 20, lambda.min.ratio = 1e-3)
      foldid = NULL
      if ('.subject' %in% names(dat_train)) {
        subjects = unique(dat_train$.subject)
        folds_subject = sample(rep(1:nfolds, length.out = length(subjects)))
        foldid = folds_subject[match(dat_train$.subject, subjects)]
      }
      cv_fit = withCallingHandlers(
        do.call(glmnet::cv.glmnet, c(list(
          X, Surv(start, stop, event), family = 'cox',
          alpha = 0, weights = weights, nfolds = nfolds, foldid = foldid,
          lambda = lambda_seq, penalty.factor = penalty_factor,
          # Breslow ties, as in coxph() above and breslow()
          cox.ties = 'breslow'), path_args)),
        warning = function(cond){
          if (grepl('did not converge', conditionMessage(cond))) invokeRestart('muffleWarning')
          # other glmnet warnings are shown, and recorded for the fallback message below
          glmnet_warn <<- c(glmnet_warn, conditionMessage(cond))
        })
      # the muffling above relies on CV not selecting the small-lambda end of the path
      if (cv_fit$lambda.min == min(cv_fit$lambda)) {
        warning('pCox: CV selected the smallest lambda on the path, where glmnet may ',
                'not have converged; the fit is nearly unpenalized, consider ',
                'model = "Cox".', call. = FALSE)
      }
      lambda_used <<- cv_fit$lambda.min
      as.vector(stats::coef(cv_fit, s = 'lambda.min'))
    }
    # glmnet can also stop with an error (e.g., 'inner loop 1; cannot correct step
    # size' in cox.fit(), on the full sample or on one of the CV folds); for a model
    # with a fallback, this is one more reason to fall back (below)
    beta = tryCatch(fit_glmnet(), error = function(e){
      if (!model %in% names(fallback_to)) stop(e)
      glmnet_err <<- conditionMessage(e)
      rep(NA_real_, ncol(X))
    })
  }
  names(beta) = colnames(X)
  lp = as.vector(X %*% beta)
  base_cumhaz = if (is.null(glmnet_err)) breslow(start, stop, event, lp, weights) else list(jump = NA_real_)
  # Fallback. With the main columns unpenalized ('pCox.int2'), glmnet must fit these
  # columns alone at the first lambda, starting from 0, and in some samples (about
  # 1-3% of the fits in simulations at n = 500, mostly bootstrap samples) it does not
  # converge there: it returns an empty model (all coefficients 0, which a converged
  # fit never gives for unpenalized columns) or diverges (exp(lp) overflows, Breslow
  # jumps not finite), although coxph() fits the same main columns without problems.
  # Such a fit is refitted with 'pCox.int3' (the same columns, factor 0.001 on the
  # main columns, which never failed in these simulations), and a failing
  # 'pCox.int3' fit with 'pCox.int', with a warning. A glmnet error is a failure too.
  # A divergence that does not overflow exp(lp) is not detected.
  if (model %in% names(fallback_to)) {
    reasons = if (!is.null(glmnet_err)) c(glmnet_error = TRUE) else
      c(nonfinite_beta = !all(is.finite(beta)),
        overflow_lp = !all(is.finite(exp(lp))),
        nonfinite_jump = !all(is.finite(base_cumhaz$jump)),
        empty_model = all(beta == 0))
    if (any(reasons)) {
      warning(model, ': the fit failed (', paste(vars, collapse = ', '), '; ',
              length(event), ' rows, ', sum(event), ' events; reason: ',
              paste(names(reasons)[reasons], collapse = '+'),
              if (!is.null(glmnet_err)) paste0(' "', glmnet_err, '"'),
              sprintf('; lp range %.3g', suppressWarnings(diff(range(lp)))),
              '; glmnet warnings: ',
              if (length(glmnet_warn)) paste(unique(substr(glmnet_warn, 1, 60)), collapse = ' | ') else 'none',
              '); refitted with model = "', fallback_to[[model]], '".', call. = FALSE)
      fit = fit_hazard(dat_train, start, stop, event, weights, vars,
                       model = fallback_to[[model]])
      fit$fallback = TRUE
      return(fit)
    }
  }
  list(beta = beta, var = attr(X, 'var'), basis = design$basis, vars = vars,
       model = model, base_cumhaz = base_cumhaz, fallback = FALSE, lambda = lambda_used)
}


#' Linear predictor of a fitted hazard model
#'
#' Computes `X beta` without centering, so that it matches the baseline hazard
#' returned by `breslow()`. Restricting `vars` gives the contribution of a subset
#' of the covariates, e.g., the term of `T1` in the model of `Lambda_3`.
#'
#' @param fit List, a model fitted by `fit_hazard()`.
#' @param dat_predict Data frame containing all covariates in `fit$vars`.
#' @param vars Character vector, a subset of `fit$vars` whose terms are included;
#'   by default all covariates of `fit`.
#' @return A numeric vector with one linear predictor per row of `dat_predict`.
#' @noRd
predict_lp = function(fit, dat_predict, vars = fit$vars){
  X = make_design(dat_predict, fit$vars, fit$model, fit$basis)$X
  # a product column of two variables has the label '<v1>:<v2>' (see make_design());
  # it is kept if both variables are in vars, so that the default vars = fit$vars
  # keeps all columns. (Before this was fixed, the product columns of two different
  # variables were dropped at prediction, although they were fitted.)
  keep = map_lgl(strsplit(attr(X, 'var'), ':', fixed = TRUE), ~all(.x %in% vars))
  as.vector(X[, keep, drop = F] %*% fit$beta[keep])
}


#' Estimate the residual censoring distribution
#'
#' Estimates `S_D(t | A)` by Kaplan-Meier within each treatment group. The residual
#' censoring time `D = C - Q` is right censored by `T2 - Q`, so the observed time is
#' `X2 - Q` with event indicator `1 - delta2`.
#'
#' @param dat_train Data frame, cleaned data with at least the columns `A`, `Q`, `X2`
#'   and `delta2`.
#' @param weights Nonnegative numeric vector of observation weights, one per row of
#'   `dat_train`.
#' @return A list of length 2 over `A = 0, 1`, each a list with two numeric vectors of
#'   the same length: the jump times (`time`) and the Kaplan-Meier estimates at these
#'   times (`surv`). If an arm has no censoring or no subjects, `time = 0` and
#'   `surv = 1`, i.e., `S_D(t | a) = 1` for all `t`; the latter also gives a warning.
#' @noRd
fit_S_D = function(dat_train, weights){
  map(0:1, function(a){
    idx = dat_train$A == a & weights > 0
    if (!any(idx)) {
      warning('No subjects with A = ', a, ' in the training data; ',
              'S_D(t | A = ', a, ') is set to 1.', call. = FALSE)
      return(list(time = 0, surv = 1))
    }
    if (sum(1 - dat_train$delta2[idx]) == 0) return(list(time = 0, surv = 1))
    km = survival::survfit(Surv(X2 - Q, 1 - delta2) ~ 1, data = dat_train[idx, ],
                           weights = weights[idx])
    list(time = km$time, surv = km$surv)
  })
}


#' Evaluate the residual censoring survival function
#'
#' Evaluates the left limit `S_D(t- | A) = P(D >= t | A)`, which is the probability
#' that a subject with residual time `t` is still uncensored at `t`.
#'
#' @param S_D_fit List, a model fitted by `fit_S_D()`.
#' @param t_eval Numeric vector of subject-specific residual times, e.g., `X1 - Q`.
#' @param A Numeric (0/1) vector of treatments, of the same length as `t_eval`.
#' @return A numeric vector of the same length as `t_eval`, not bounded below.
#' @noRd
eval_S_D = function(S_D_fit, t_eval, A){
  out = numeric(length(t_eval))
  for (a in 0:1){
    idx = A == a
    pos = findInterval(t_eval[idx], S_D_fit[[a + 1]]$time, left.open = T)
    out[idx] = c(1, S_D_fit[[a + 1]]$surv)[pos + 1]
  }
  out
}


#' Estimate the truncation distribution
#'
#' Estimates `G(t | A, Z)` on the reversed time scale `s = tau0 - t`: `Q` is right
#' truncated by `T`, so `tau0 - Q` is left truncated by `tau0 - T`, and the model is
#' fitted to the data `(tau0 - X1, tau0 - Q]` among the subjects with `T` observed
#' (`Delta = 1`), with IPCW weights `1/S_D(X1 - Q | A)`.
#'
#' The weights are needed because the risk set of `Q` at `q`, `{Q <= q < T}`, involves
#' `T`, which is unknown for a subject censored before `q`. On the reversed time
#' scale, censoring of `T` makes the entry time `tau0 - T` unknown, which the
#' product-limit form cannot handle, and using `X1` in place of `T` is biased because
#' `X1 = min(T, Q + D)` depends on `Q`. Since `D` is independent of `(Q, T)` given `A`,
#' `E[Delta I(Q <= q < T)/S_D(T - Q | A) | Q, T, A] = I(Q <= q < T)`.
#'
#' With `model = 'Cox'`, `'Cox.quad'`, `'pCox'`, `'pCox.int'`, `'pCox.int2'` or `'pCox.int3'`, `G` follows a (penalized) Cox model
#' in `(A, Z)` on the reversed time scale. With `model = 'KM'`, the covariates are
#' ignored and `G(t | A)` is estimated within each treatment group by the IPCW
#' product-limit estimator on the reversed time scale, i.e., Lynden-Bell's estimator
#' for right-truncated data with inverse probability of censoring weights. This
#' assumes `G(t | A, Z) = G(t | A)`.
#'
#' @param dat_train Data frame, cleaned data with at least the columns `Q`, `X1`, `A`,
#'   `Delta` and the covariates in `Zs`.
#' @param weights Nonnegative numeric vector of observation weights, one per row of
#'   `dat_train`.
#' @param S_D_fit List, a model fitted by `fit_S_D()`.
#' @param Zs Character vector of covariate names; not used for `model = 'KM'`.
#' @param model Character scalar, `'Cox'`, `'Cox.quad'`, `'pCox'`, `'pCox.int'`, `'pCox.int2'`, `'pCox.int3'` or `'KM'`.
#' @param tau0 Numeric scalar, the origin of the reversed time scale, larger than all
#'   observed times.
#' @param S_min Numeric scalar in `(0, 1)`, lower bound of `S_D` in the weights.
#' @return A list with the element `tau0`. For the Cox models, the model fitted by
#'   `fit_hazard()` on the reversed time scale. For `model = 'KM'`, the elements
#'   `model = 'KM'` and `KM`, a list over `a = 0, 1` with two numeric vectors of the
#'   same length: the jump times on the reversed time scale (`time`), increasing, and
#'   the Kaplan-Meier estimates of `P(tau0 - Q > s | a)` at these times (`surv`). An
#'   arm without subjects has empty vectors, i.e., `G(t | a) = 1` for all `t`.
#' @noRd
fit_G = function(dat_train, weights, S_D_fit, Zs, model, tau0, S_min, lambda_fix = NULL){
  idx = dat_train$Delta == 1
  dat = dat_train[idx, , drop = F]
  weights_G = weights[idx]/pmax(eval_S_D(S_D_fit, dat$X1 - dat$Q, dat$A), S_min)
  if (model == 'KM') {
    KM = map(0:1, function(a){
      j = dat$A == a & weights_G > 0
      if (!any(j)) return(list(time = numeric(0), surv = numeric(0)))
      # timefix = FALSE: the reversed times tau0 - Q can differ only in the last bits,
      # and are distinct truncation times that must not be merged
      km = survival::survfit(Surv(tau0 - X1, tau0 - Q, rep(1, sum(j))) ~ 1,
                             data = dat[j, ], weights = weights_G[j], timefix = F)
      list(time = km$time, surv = km$surv)
    })
    return(list(model = 'KM', KM = KM, tau0 = tau0))
  }
  G_fit = fit_hazard(dat, start = tau0 - dat$X1, stop = tau0 - dat$Q,
                     event = rep(1, nrow(dat)), weights = weights_G,
                     vars = c('A', Zs), model = model, lambda_fix = lambda_fix)
  G_fit$tau0 = tau0
  G_fit
}


#' Evaluate the truncation distribution
#'
#' Evaluates `G(t | A, Z) = exp{-exp(lp(A, Z)) sum_{q_j > t} dH0_j}`, where `dH0_j` are
#' the jumps of the baseline reverse time cumulative hazard at the truncation times
#' `q_j = tau0 - s_j`.
#'
#' Derivation: `fit_G()` fits a Cox model to the reverse time `S* = tau0 - Q`, which
#' is left truncated by `tau0 - X1`, with Breslow jumps `dH0_j` at the times `s_j`. The
#' fitted model gives `P(S* >= s | A, Z) = exp{-exp(lp(A, Z)) sum_{s_j < s} dH0_j}`.
#' Since `{Q <= t} = {S* >= tau0 - t}` and `s_j < tau0 - t` if and only if `q_j > t`,
#' setting `s = tau0 - t` gives the formula above. Equivalently,
#' `G(t | A, Z) = G_0(t)^exp(lp(A, Z))` with `G_0(t) = exp(-sum_{q_j > t} dH0_j)`, a
#' proportional reverse hazards model for `Q`.
#'
#' The sum is the baseline cumulative hazard `H_0(s)` at its left limit `s = (tau0 - t)-`,
#' so `G(t | A, Z) = P(Q <= t | A, Z)` is right-continuous in `t`, like a CDF.
#' Reading the right-continuous `H_0` directly at `tau0 - t` would give the
#' left-continuous `G(t- | A, Z) = P(Q < t | A, Z)` instead, because reversing time
#' flips the side of each jump. The two differ only at the jump points `q_j`, which
#' matters here because the grid contains every observed `Q` and `dG` is obtained by
#' differencing `G` on the grid.
#'
#' Below the smallest truncation time `q_1` the formula would give
#' `exp{-exp(lp(A, Z)) sum_j dH0_j} > 0`, a leftover of the `exp(-H)` form rather than
#' a probability (`Q` has no support there in the data), so `G(t | A, Z)` is set to 0
#' for `t < q_1` and the jump at `q_1` carries all the remaining mass, making `G` a
#' proper CDF.
#'
#' For `model = 'KM'`, `eval_G_KM()` evaluates the Kaplan-Meier fits instead.
#'
#' @param G_fit List, a model fitted by `fit_G()`.
#' @param dat_predict Data frame containing `A` and the covariates of `G_fit`.
#' @param t_eval Numeric vector. If `on_grid = FALSE`, one time point per row of
#'   `dat_predict`; if `on_grid = TRUE`, a grid of time points shared by all subjects.
#' @param on_grid Logical scalar; see `t_eval`.
#' @return If `on_grid = FALSE`, a numeric vector with `G(t_eval[i] | A_i, Z_i)`, one
#'   per row of `dat_predict`. If `on_grid = TRUE`, an `n_pred x length(t_eval)`
#'   numeric matrix of `G(t | A, Z)`, whose jumps on the grid are
#'   `G - cbind(0, G[, -length(t_eval)])` when `min(t_eval) <= q_1`. The values are not
#'   bounded below.
#' @noRd
eval_G = function(G_fit, dat_predict, t_eval, on_grid = F){
  if (G_fit$model == 'KM') return(eval_G_KM(G_fit, dat_predict, t_eval, on_grid))
  # reversed times s_j = tau0 - q_j, in increasing order, and the jumps dH0_j
  s_jump = G_fit$base_cumhaz$time
  dH0 = G_fit$base_cumhaz$jump
  exp_lp = exp(predict_lp(G_fit, dat_predict))
  # H0_above_t = sum_{q_j > t} dH0_j = sum_{s_j < s} dH0_j with s = tau0 - t, i.e.,
  # H_0(s-); findInterval(left.open = TRUE) counts s_j < s. The comparison is made on
  # the reversed scale, where s_j and tau0 - t are computed the same way:
  # tau0 - (tau0 - Q) often differs from Q in the last bit, which would put the jump
  # at Q on the wrong side of t = Q
  s = G_fit$tau0 - t_eval
  H0_above_t = c(0, cumsum(dH0))[findInterval(s, s_jump, left.open = T) + 1]
  # G(t | A, Z) = exp{-exp(lp) H0_above_t}, and 0 below q_1, i.e., beyond the largest
  # reversed time
  below_q1 = if (length(s_jump) > 0) s > s_jump[length(s_jump)] else rep(F, length(t_eval))
  if (on_grid) {
    # every subject at every time point: n_pred x length(t_eval) matrix
    G = exp(-outer(exp_lp, H0_above_t))
    G[, below_q1] = 0
  } else {
    # subject i at its own time t_eval[i], e.g., G(X1_i | A_i, Z_i) in fit_PS();
    # elementwise, avoiding the n_pred x m matrix of the grid version
    G = exp(-exp_lp*H0_above_t)
    G[below_q1] = 0
  }
  G
}


#' Evaluate the truncation distribution estimated within each treatment group
#'
#' Evaluates the IPCW Kaplan-Meier fits of `fit_G(model = 'KM')`. Since
#' `{Q <= t} = {tau0 - Q >= tau0 - t}`, `G(t | a)` is the left limit of the
#' reversed-time Kaplan-Meier curve of arm `a` at `s = tau0 - t`, as in `eval_S_D()`;
#' this makes `G` right-continuous in `t`. As in `eval_G()`, `G` is 0 below the
#' smallest truncation time `q_1` of the arm: the risk set at `q_1` contains only
#' subjects with `Q = q_1`, so the curve drops to 0 at the largest reversed time.
#'
#' @inheritParams eval_G
#' @param G_fit List, a model fitted by `fit_G()` with `model = 'KM'`.
#' @return As for `eval_G()`, with `G(t | A)` in place of `G(t | A, Z)`.
#' @noRd
eval_G_KM = function(G_fit, dat_predict, t_eval, on_grid = F){
  n_pred = nrow(dat_predict)
  G = if (on_grid) matrix(0, n_pred, length(t_eval)) else numeric(n_pred)
  for (a in 0:1) {
    idx = dat_predict$A == a
    if (!any(idx)) next
    km = G_fit$KM[[a + 1]]
    # evaluated on the reversed scale, where km$time and tau0 - t are computed the
    # same way: tau0 - (tau0 - Q) often differs from Q in the last bit, which would
    # put the jump at Q on the wrong side of t = Q
    s = G_fit$tau0 - (if (on_grid) t_eval else t_eval[idx])
    G_a = c(1, km$surv)[findInterval(s, km$time, left.open = T) + 1]
    if (on_grid) G[idx, ] = rep(G_a, each = sum(idx)) else G[idx] = G_a
  }
  G
}


#' Estimate the propensity score
#'
#' Estimates `pi(Z)` by weighted logistic regression (`model = 'logit'`), weighted
#' logistic regression on the squared covariates (`model = 'logit.quad'`,
#' misspecified, for simulations) or weighted gradient boosting (`model = 'gbm'`) of
#' `A` on `Z` among the subjects with `T`
#' observed (`Delta = 1`), with the inverse probability of truncation and censoring
#' weights `1/{G(X1 | A, Z) S_D(X1 - Q | A)}`, normalized to mean 1.
#'
#' The weights are needed because the observed subjects are a biased sample of the
#' population before truncation, and `pi(Z)` is defined in that population.
#'
#' @param dat_train Data frame, cleaned data with at least the columns `Q`, `X1`, `A`,
#'   `Delta` and the covariates in `Zs`.
#' @param weights Nonnegative numeric vector of observation weights, one per row of
#'   `dat_train`.
#' @param S_D_fit List, a model fitted by `fit_S_D()`.
#' @param G_fit List, a model fitted by `fit_G()`.
#' @param Zs Character vector of covariate names.
#' @param model Character scalar, `'logit'`, `'logit.quad'` or `'gbm'`.
#' @param S_min Numeric scalar in `(0, 1)`, lower bound of `S_D` in the weights.
#' @param G_min Numeric scalar in `(0, 1)`, lower bound of `G` in the weights.
#' @return The fitted `glm` or `gbm` object; for `gbm`, with the additional element
#'   `best_tree`, an integer scalar, the number of trees selected by
#'   cross-validation.
#' @noRd
fit_PS = function(dat_train, weights, S_D_fit, G_fit, Zs, model, S_min, G_min,
                  n_trees_fix = NULL){
  idx = dat_train$Delta == 1
  dat = dat_train[idx, , drop = F]
  weights_PS = weights[idx]/pmax(eval_G(G_fit, dat, dat$X1), G_min)/
    pmax(eval_S_D(S_D_fit, dat$X1 - dat$Q, dat$A), S_min)
  # rescale to mean 1 so that the weights sum to the number of subjects; this does
  # not change the logit fit, but keeps weight-based quantities in gbm (e.g., node
  # sizes) on the scale of observation counts, since 1/{G S_D} >= 1 inflates them
  weights_PS = weights_PS/mean(weights_PS)
  dat = dat[, c('A', Zs), drop = F]
  # misspecified model: the squares of the covariates in place of the covariates
  if (model == 'logit.quad') dat[Zs] = dat[Zs]^2
  if (model %in% c('logit', 'logit.quad')) {
    # quasibinomial gives the same coefficients as binomial but avoids the
    # 'non-integer #successes' warning caused by the non-integer weights
    PS_fit = glm(A ~ ., data = dat, family = quasibinomial, weights = weights_PS)
  }
  if (model == 'gbm') {
    # n.trees = 3000 is an upper bound (a small shrinkage needs many trees). Since
    # boosting is sequential, each of the 5 CV fits yields the held-out deviance
    # after every iteration; gbm.perf() picks the minimizer of the averaged curve as
    # best_tree. Only the number of trees is tuned.
    #
    # frozen tuning (boot_freeze_tuning in causalAIPWtrunc()): n_trees_fix trees,
    # without CV
    if (!is.null(n_trees_fix)) {
      utils::capture.output(suppressMessages(
        PS_fit <- gbm::gbm(A ~ ., data = dat, distribution = 'bernoulli',
                           n.trees = n_trees_fix, interaction.depth = 2, shrinkage = 0.01,
                           weights = weights_PS, n.cores = 1, verbose = F)))
      PS_fit$best_tree = n_trees_fix
      return(PS_fit)
    }
    # gbm prints the cross-validation progress even when verbose = FALSE
    utils::capture.output(suppressMessages(
      PS_fit <- gbm::gbm(A ~ ., data = dat, distribution = 'bernoulli',
                         n.trees = 3000, interaction.depth = 2, shrinkage = 0.01,
                         weights = weights_PS, cv.folds = 5, n.cores = 1, verbose = F)))
    PS_fit$best_tree = gbm::gbm.perf(PS_fit, method = 'cv', plot.it = F)
  }
  PS_fit
}


#' Predict the propensity score
#'
#' @param PS_fit A `glm` or `gbm` object fitted by `fit_PS()`.
#' @param dat_predict Data frame containing the covariates in `Zs`.
#' @param Zs Character vector of covariate names.
#' @param model Character scalar, `'logit'`, `'logit.quad'` or `'gbm'`, as in
#'   `fit_PS()`.
#' @return A numeric vector with one propensity score per row of `dat_predict`, not
#'   clipped.
#' @noRd
predict_PS_trunc = function(PS_fit, dat_predict, Zs, model){
  newdata = dat_predict[, Zs, drop = F]
  if (model == 'logit.quad') newdata[Zs] = newdata[Zs]^2
  # type = 'response' gives P(A = 1 | Z) instead of the log-odds
  if (model %in% c('logit', 'logit.quad')) {
    PS = predict(PS_fit, newdata = newdata, type = 'response')
  }
  if (model == 'gbm') {
    # use only the first best_tree trees, the number chosen by cross-validation
    PS = predict(PS_fit, newdata = newdata, n.trees = PS_fit$best_tree, type = 'response')
  }
  # drop the names (glm) so that a plain numeric vector is returned
  as.vector(PS)
}


#' Fit all nuisance models on `dat_train` and evaluate them on `dat_predict`
#'
#' Fits all nuisance models on `dat_train` and evaluates them for the subjects in
#' `dat_predict` on `grid`. The models are fitted separately, so that the transition
#' rates do not depend on `(pi, G, S_D)`: `S_D`, then `G` (with inverse probability
#' of censoring weights), then `pi` (with inverse probability of truncation and
#' censoring weights); `Lambda_1`, `Lambda_2` and `Lambda_3` by (penalized) Cox
#' models with left-truncated risk sets.
#'
#' @param dat_train Data frame, cleaned data used to fit the nuisance models.
#' @param dat_predict Data frame, cleaned data at which the nuisance models are
#'   evaluated, with `n_pred` rows.
#' @param grid Numeric vector, the sorted unique values of `(Q, X1, X2)` in the full
#'   data, of length `m`.
#' @param weights_train Nonnegative numeric vector of observation weights, one per row
#'   of `dat_train`.
#' @param Zs Character vector of covariate names.
#' @param PS_model Character scalar, the model for `pi`: `'logit'`, `'logit.quad'`
#'   or `'gbm'`.
#' @param trunc_model Character scalar, the model for `G`: `'Cox'`, `'Cox.quad'`,
#'   `'pCox'`, `'pCox.int'`, `'pCox.int2'`, `'pCox.int3'` or `'KM'` (within each treatment group, see `fit_G()`).
#' @param time_model Character scalar, the model for the transition rates: `'Cox'`,
#'   `'Cox.quad'`, `'pCox'`, `'pCox.int'`, `'pCox.int2'` or `'pCox.int3'`.
#' @param S_min Numeric scalar in `(0, 1)`, lower bound of `S_D` in the weights and in
#'   the returned `S_D_*` elements.
#' @param G_min Numeric scalar in `(0, 1)`, lower bound of `G` in the weights of
#'   `fit_PS()`; the returned `G` is not bounded.
#' @return A list with elements
#'   * `PS`: numeric vector of length `n_pred`, `pi(Z)`, not clipped;
#'   * `G`: `n_pred x m` numeric matrix, `G(t | A, Z)` at the observed treatment. It
#'     is 0 below the smallest truncation time in `dat_train`, which is on the grid,
#'     so the jumps of `G` on the grid are `G - cbind(0, G[, -m])`;
#'   * `Lambda1`, `Lambda2`: lists over `a = 0, 1` of `n_pred x m` numeric matrices,
#'     `Lambda_j(t | a, Z)`;
#'   * `lp3`: list over `a = 0, 1` of `n_pred x m` numeric matrices, the linear
#'     predictor `lp3(u, a, Z)` of `Lambda_3` given `T1 = u` for `u` in `grid`, so
#'     that `Lambda_3(t | u, a, Z) = {B3(t) - B3(u)} exp{lp3(u, a, Z)}`. This follows
#'     from the Cox model `b3(s) exp{lp3(u, a, Z)}` for the hazard of
#'     `T2` at `s > u`, with `T1 = u` as a covariate, integrated over `(u, t]`;
#'   * `B3`: `n_pred x m` numeric matrix with identical rows, the baseline
#'     cumulative hazard of `Lambda_3` on the grid (its jumps are computed where
#'     needed, as for `Lambda1` and `Lambda2`);
#'   * `S_D_X1`: numeric vector of length `n_pred`, `S_D(X1 - Q | A)`, used only for
#'     `Lambda_1` and `Lambda_2`;
#'   * `S_D_t`: `n_pred x m` numeric matrix, `S_D(t - Q | A)`, used only for the IPW
#'     weight of `Lambda_3`;
#'   * `S_D_X3tilde`: `n_pred x m` numeric matrix, `S_D(X3_tilde(t) - Q | A)`, with
#'     `X3_tilde(t) = max{X1, min(X2, t)}`, used only for the augmentation terms of
#'     `Lambda_3`;
#'   * `S_D_X3tilde_t2` (only if `time_S_D` is given): `n_pred x length(time_S_D)`
#'     numeric matrix, `S_D(X3_tilde(t2) - Q | A)` at `t2` in `time_S_D`, used only by
#'     the direct estimator of the bivariate CDF (`CDF_direct_trunc()`), which needs it at
#'     the exact time points of interest rather than at grid points;
#'
#'   where `S_D` is evaluated as `P(D >= t | A)` (see `eval_S_D()`) and bounded below
#'   by `S_min`. Although `S_D` depends only on `A`, these quantities are stored per
#'   subject because each is evaluated at a subject-specific residual time (e.g.,
#'   `t - Q_i`).
#' @noRd
nuisance_trunc_fit_predict = function(dat_train, dat_predict, grid, weights_train, Zs,
                                      PS_model, trunc_model, time_model,
                                      S_min, G_min, tuning = NULL, time_S_D = NULL){
  n_pred = nrow(dat_predict)
  m = length(grid)
  tau0 = max(grid) + 1

  # residual censoring S_D(t | A): Kaplan-Meier within each treatment group
  S_D_fit = fit_S_D(dat_train, weights_train)

  # truncation distribution G(t | A, Z)
  G_fit = fit_G(dat_train, weights_train, S_D_fit, Zs, trunc_model, tau0, S_min,
                lambda_fix = tuning$G)
  G_grid = eval_G(G_fit, dat_predict, grid, on_grid = T)

  # propensity score
  PS_fit = fit_PS(dat_train, weights_train, S_D_fit, G_fit, Zs, PS_model, S_min, G_min,
                  n_trees_fix = tuning$trees)
  PS = predict_PS_trunc(PS_fit, dat_predict, Zs, PS_model)

  # Lambda1 and Lambda2: cumulative cause-specific hazards of T, left truncated by Q.
  # predict_Lambda_cause(j) fits the hazard of status j and returns a list over
  # a = 0, 1 of n_pred x m matrices of Lambda_j(grid | a, Z)
  predict_Lambda_cause = function(j){
    fit = fit_hazard(dat_train, start = dat_train$Q, stop = dat_train$X1,
                     event = 1*(dat_train$status == j), weights = weights_train,
                     vars = c('A', Zs), model = time_model,
                     lambda_fix = tuning[[paste0('Lambda', j)]])
    lambda_cause[j] <<- fit$lambda
    base_grid = cum_step(fit$base_cumhaz$time, fit$base_cumhaz$jump, grid)
    map(0:1, ~exp(predict_lp(fit, mutate(dat_predict, A = .x))) %o% base_grid)
  }
  lambda_cause = c(NA_real_, NA_real_)
  Lambda1 = predict_Lambda_cause(1)
  Lambda2 = predict_Lambda_cause(2)

  # Lambda3(t | t1, A, Z): cumulative hazard of T2 among subjects with delta1 = 1,
  # left truncated by X1 = T1, with T1 as a covariate (no conditional Markov assumption)
  #
  # X2 > X1 is required because Surv() needs start < stop. Excluding X2 = X1 loses
  # nothing: these subjects are censored at T1 or have a tie T1 = T2, which is not a
  # Lambda3 event as N3(t) = 1(T1 < T2 <= t), and have no risk time after T1.
  has_T1 = dat_train$delta1 == 1
  followed_after_T1 = dat_train$X2 > dat_train$X1
  in_Lambda3_fit = has_T1 & followed_after_T1
  dat3 = mutate(dat_train[in_Lambda3_fit, , drop = F], T1 = X1)
  Lambda3_fit = fit_hazard(dat3, start = dat3$X1, stop = dat3$X2, event = dat3$delta2,
                      weights = weights_train[in_Lambda3_fit], vars = c('A', Zs, 'T1'),
                      model = time_model, lambda_fix = tuning$Lambda3)
  B3 = cum_step(Lambda3_fit$base_cumhaz$time, Lambda3_fit$base_cumhaz$jump, grid)
  if (time_model %in% c('pCox.int', 'pCox.int2', 'pCox.int3', 'pCox.int5', 'pCox.lin7',
                        'pCox.cross5', 'pCox.int5.def', 'pCox.cross5.def')) {
    # T1 interacts with (A, Z), so lp3(u, a, z) is computed at every grid point u,
    # in chunks of grid points to limit the size of the design matrix
    lp3 = map(0:1, function(a){
      dat_a = mutate(dat_predict, A = a)
      chunks = split(seq_len(m), ceiling(seq_len(m)/max(1, floor(2e4/n_pred))))
      do.call(cbind, map(chunks, function(k){
        dat_k = dat_a[rep(seq_len(n_pred), length(k)), , drop = F]
        dat_k$T1 = rep(grid[k], each = n_pred)
        matrix(predict_lp(Lambda3_fit, dat_k), n_pred, length(k))
      }))
    })
  } else {
    # the linear predictor is additive in T1: lp3(u, a, z) = lp3(0, a, z) + lp_T1(u)
    lp_T1 = predict_lp(Lambda3_fit, mutate(dat_predict[rep(1, m), , drop = F], T1 = grid), vars = 'T1')
    lp3 = map(0:1, ~outer(predict_lp(Lambda3_fit, mutate(dat_predict, A = .x, T1 = 0),
                                     vars = c('A', Zs)), lp_T1, '+'))
  }

  # S_D at the time points needed by the estimators
  S_D_X1 = eval_S_D(S_D_fit, dat_predict$X1 - dat_predict$Q, dat_predict$A)
  t_mat = matrix(grid, n_pred, m, byrow = T)
  A_mat = rep(dat_predict$A, m)
  S_D_t = matrix(eval_S_D(S_D_fit, as.vector(t_mat - dat_predict$Q), A_mat), n_pred, m)
  X3_tilde = pmax(dat_predict$X1, pmin(dat_predict$X2, t_mat))
  S_D_X3tilde = matrix(eval_S_D(S_D_fit, as.vector(X3_tilde - dat_predict$Q), A_mat), n_pred, m)
  # S_D(X3_tilde(t2) - Q | A) at the exact time points t2 in time_S_D, if requested
  if (!is.null(time_S_D)) {
    L = length(time_S_D)
    X3_tilde_t2 = pmax(dat_predict$X1,
                       pmin(dat_predict$X2, matrix(time_S_D, n_pred, L, byrow = T)))
    S_D_X3tilde_t2 = matrix(eval_S_D(S_D_fit, as.vector(X3_tilde_t2 - dat_predict$Q),
                                     rep(dat_predict$A, L)), n_pred, L)
  }

  # Lambda1 and Lambda2 are returned in full for a = 0, 1, but Lambda3(t | u, a, Z)
  # also depends on T1 = u, so its full form would be an n_pred x m x m array per arm.
  # It is returned in the factored Cox form
  #   Lambda3(t | u, a, Z) = {B3(t) - B3(u)} exp{lp3(u, a, Z)},
  # with lp3 a list over a = 0, 1; trunc_aug_cpp() assembles the values it needs.
  # B3 is stored per subject because cross-fitting gives each fold its own baseline.
  out = list(PS = PS,
       G = G_grid,
       Lambda1 = Lambda1, Lambda2 = Lambda2,
       lp3 = lp3,
       B3 = matrix(B3, n_pred, m, byrow = T),
       S_D_X1 = pmax(S_D_X1, S_min), S_D_t = pmax(S_D_t, S_min), S_D_X3tilde = pmax(S_D_X3tilde, S_min),
       # the tuning of the fits: the penalty of the pCox-type models (NA otherwise)
       # and the number of trees of gbm (NA otherwise), see boot_freeze_tuning
       tuning = list(G = if (is.null(G_fit$lambda)) NA_real_ else G_fit$lambda,
                     Lambda1 = lambda_cause[1], Lambda2 = lambda_cause[2],
                     Lambda3 = Lambda3_fit$lambda,
                     trees = if (PS_model == 'gbm') PS_fit$best_tree else NA_real_))
  if (!is.null(time_S_D)) out$S_D_X3tilde_t2 = pmax(S_D_X3tilde_t2, S_min)
  out
}


#' Estimate the nuisance parameters, with or without cross-fitting
#'
#' Estimates the nuisance parameters for all subjects in `data`, either on the whole
#' sample (`crossfit = FALSE`) or by `k`-fold cross-fitting, where the nuisances of
#' the subjects in each fold are estimated from the other folds.
#'
#' @param data Data frame, cleaned data with `n` rows.
#' @param grid Numeric vector, the sorted unique values of `(Q, X1, X2)` in `data`.
#' @param weights Nonnegative numeric vector of observation weights, one per row of
#'   `data`.
#' @param Zs Character vector of covariate names.
#' @param PS_model Character scalar, the model for `pi`: `'logit'`, `'logit.quad'`
#'   or `'gbm'`.
#' @param trunc_model Character scalar, the model for `G`: `'Cox'`, `'Cox.quad'`,
#'   `'pCox'`, `'pCox.int'`, `'pCox.int2'`, `'pCox.int3'` or `'KM'` (within each treatment group, see `fit_G()`).
#' @param time_model Character scalar, the model for the transition rates: `'Cox'`,
#'   `'Cox.quad'`, `'pCox'`, `'pCox.int'`, `'pCox.int2'` or `'pCox.int3'`.
#' @param crossfit Logical scalar; whether to use cross-fitting.
#' @param k Integer scalar, the number of folds, between 2 and `n`.
#' @param shuffle Logical scalar; if `TRUE`, the rows are shuffled before forming the
#'   folds.
#' @param PS_min Numeric scalar in `[0, 0.5)`, lower bound of the propensity score;
#'   `pi(Z)` is clipped to `[PS_min, 1 - PS_min]`.
#' @param S_min Numeric scalar in `(0, 1)`, lower bound of `S_D`, as in
#'   `nuisance_trunc_fit_predict()`.
#' @param G_min Numeric scalar in `(0, 1)`, lower bound of `G`, as in
#'   `nuisance_trunc_fit_predict()`.
#' @param silent Logical scalar; if `TRUE`, suppresses progress messages.
#' @param time_S_D Optional numeric vector of time points `t2` at which
#'   `S_D(X3_tilde(t2) - Q | A)` is also returned, see `nuisance_trunc_fit_predict()`.
#' @return The list returned by `nuisance_trunc_fit_predict()` for all `n` subjects,
#'   in the order of the rows of `data`, with `PS` clipped, and the additional element
#'   `runtime`, a `difftime` object.
#' @noRd
nuisance_trunc = function(data, grid, weights, Zs,
                          PS_model = 'logit', trunc_model = 'Cox', time_model = 'Cox',
                          crossfit = F, k = 5, shuffle = T,
                          PS_min = 0.1, S_min = 0.05, G_min = 0.01, silent = T,
                          tuning = NULL, time_S_D = NULL){
  start_time = Sys.time()
  n = nrow(data)

  if (!crossfit) {
    if (!silent) message('Fitting nuisance models on the whole sample')
    nuisance = nuisance_trunc_fit_predict(data, data, grid, weights, Zs,
                                      PS_model, trunc_model, time_model, S_min, G_min,
                                      tuning, time_S_D)
    nuisance$tuning = list(nuisance$tuning)
  } else {
    if (!'.subject' %in% names(data)) {
      folds = cut(1:n, breaks = k, labels = F)
      if (shuffle) folds = sample(folds, length(folds))
    } else {
      # bootstrap sample with boot_subject_folds (see causalAIPWtrunc()): folds of
      # subjects, so that the copies of a subject fall in the same fold
      subjects = unique(data$.subject)
      folds_subject = cut(seq_along(subjects), breaks = k, labels = F)
      if (shuffle) folds_subject = sample(folds_subject, length(folds_subject))
      folds = folds_subject[match(data$.subject, subjects)]
    }
    fold_ls = map(1:k, function(fold){
      if (!silent) message('Cross-fitting fold: ', fold)
      infold = folds == fold
      nuisance_trunc_fit_predict(dat_train = data[!infold, , drop = F],
                                 dat_predict = data[infold, , drop = F], grid,
                                 weights_train = weights[!infold], Zs,
                                 PS_model, trunc_model, time_model, S_min, G_min,
                                 tuning, time_S_D)
    })
    # the tuning of each fold, a list over the folds; not stacked below
    tuning_folds = map(fold_ls, ~.x$tuning)
    fold_ls = map(fold_ls, function(f){ f$tuning = NULL; f })
    # put the out-of-fold predictions back in the original order
    stack_folds = function(get_piece){
      pieces = map(fold_ls, get_piece)
      if (is.matrix(pieces[[1]])) {
        out = matrix(NA_real_, n, ncol(pieces[[1]]))
        for (fold in 1:k) out[folds == fold, ] = pieces[[fold]]
      } else {
        out = numeric(n)
        for (fold in 1:k) out[folds == fold] = pieces[[fold]]
      }
      out
    }
    # stack every element returned by nuisance_trunc_fit_predict(): vectors
    # (PS, S_D_X1) and matrices (G, B3, S_D_t, S_D_X3tilde) directly, and the
    # arm-specific lists (Lambda1, Lambda2, lp3) separately for each arm
    # fold 1's list as a template for the names and structure; every element is
    # overwritten below
    nuisance = fold_ls[[1]]
    for (name in names(nuisance)){
      if (is.list(nuisance[[name]])) {
        # arm-specific nuisances, a list over a = 0, 1
        nuisance[[name]] = map(1:2, function(j) stack_folds(function(f) f[[name]][[j]]))
      } else {
        nuisance[[name]] = stack_folds(function(f) f[[name]])
      }
    }
    nuisance$tuning = tuning_folds
  }

  nuisance$PS = pmin(pmax(nuisance$PS, PS_min), 1 - PS_min)
  # tuning is NA for the models without tuning, and is not checked
  has_NA = map_lgl(nuisance[names(nuisance) != 'tuning'],
                   ~if (is.list(.x)) any(map_lgl(.x, anyNA)) else anyNA(.x))
  if (any(has_NA)) stop('Nuisance estimates contain NA: ', paste(names(has_NA)[has_NA], collapse = ', '))
  nuisance$runtime = round(Sys.time() - start_time, 2)
  nuisance
}
