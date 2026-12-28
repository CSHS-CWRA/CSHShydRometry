# Prediction, and delta-method limits.

#' @rdname predict.rating_curve
#' @export
predict.rc_powerlaw2 <- function(
  object,
  ...,
  new_stage = NULL,
  conflev = NULL,
  predlev = NULL,
  pred_sd = FALSE,
  method = c("delta", "boot")
) {
  method <- rlang::arg_match(method)
  checkmate::assert_flag(pred_sd)
  checkmate::assert_number(conflev, null.ok = TRUE, lower = 0, upper = 1)
  checkmate::assert_number(predlev, null.ok = TRUE, lower = 0, upper = 1)
  if (anyNA(new_stage)) {
    return(predict_at_present(
      new_stage,
      conflev,
      predlev,
      pred_sd = pred_sd,
      compute = function(stage) {
        stats::predict(
          object,
          new_stage = stage,
          conflev = conflev,
          predlev = predlev,
          pred_sd = pred_sd,
          method = method,
          ...
        )
      }
    ))
  }
  if (method == "delta" && has_scatter(object$settings$variance)) {
    rlang::check_dots_empty()
    return(scatter_limits(object, new_stage, conflev, predlev, pred_sd))
  }
  # the work is done by an internal function for each method, which resolves
  # new_stage and checks that ... holds only arguments it takes
  limits_fun <- switch(
    method,
    delta = delta_limits_2seg,
    boot = boot_limits
  )
  limits_fun(
    object,
    new_stage = new_stage,
    conflev = conflev,
    predlev = predlev,
    pred_sd = pred_sd,
    ...
  )
}


#' Delta-method limits for a two-segment fit
#'
#' The `method = "delta"` back end of [predict.rc_powerlaw2()]. It
#' linearises the curve about the estimates, holding the breakpoint fixed, so
#' the band jumps at the breakpoint. Under `var_const()` and `var_spec()` it
#' uses [investr::predFit()]; under `var_prop()`, `nlspw_limits()`.
#'
#' @param object An `rc_powerlaw2` fit.
#' @param ... Must be empty.
#' @param new_stage,conflev,predlev,pred_sd As in
#'   [predict.rc_powerlaw2()].
#' @return A tibble; see [predict.rc_powerlaw2()] for the columns.
#' @noRd
delta_limits_2seg <- function(
  object,
  ...,
  new_stage = NULL,
  conflev = NULL,
  predlev = NULL,
  pred_sd = FALSE
) {
  rlang::check_dots_empty()
  stage <- if (is.null(new_stage)) stage_grid(object) else new_stage
  # NA stages are allowed, and come back as NA rows, by
  # predict.rc_powerlaw2(); Inf is an error
  checkmate::assert_numeric(
    stage,
    min.len = 1L,
    finite = TRUE,
    any.missing = TRUE
  )
  checkmate::assert_number(conflev, null.ok = TRUE, lower = 0, upper = 1)
  checkmate::assert_number(predlev, null.ok = TRUE, lower = 0, upper = 1)
  predlim <- !is.null(predlev)
  conflim <- !is.null(conflev)
  if (predlim && object$settings$variance$type == "spec") {
    message("Note: prediction limits cannot be computed for specified weights")
  }
  stage_df <- data.frame(stage = stage)
  mod <- object[["model"]]
  wts_code <- object$settings$variance$type
  # point predictions (fitted mean discharge) at the requested stages
  yvec <- unname(stats::predict(mod, newdata = stage_df))
  out_df <- data.frame(stage = stage, fit = yvec)
  # Confidence limits (uncertainty in the mean curve). Route by weighting:
  # unweighted/user-weighted -> delta method; proportional -> nlspw_limits().
  if (conflim) {
    if (wts_code == "const" || wts_code == "spec") {
      ci_mat <- investr::predFit(
        mod,
        newdata = stage_df,
        interval = "confidence",
        level = conflev
      )
    } else {
      ci_mat <- nlspw_limits(
        mod,
        type = "confidence",
        level = conflev,
        stage = stage
      )
    }
    ci_mat <- ci_mat[, c("lwr", "upr"), drop = FALSE]
    colnames(ci_mat) <- paste0("ci_", colnames(ci_mat))
    out_df <- cbind(out_df, as.data.frame(ci_mat))
  }
  # Prediction limits (mean uncertainty + observation scatter). Under "spec"
  # weights the observation variances are not recoverable, so the columns are
  # returned as NA rather than dropped -- the caller gets the same shape of
  # answer whatever the weighting, as the other methods also do.
  if (predlim) {
    if (wts_code == "spec") {
      out_df$pi_lwr <- NA_real_
      out_df$pi_upr <- NA_real_
    } else {
      if (wts_code == "const") {
        pi_mat <- investr::predFit(
          mod,
          newdata = stage_df,
          interval = "prediction",
          level = predlev
        )
      } else {
        pi_mat <- nlspw_limits(
          mod,
          type = "prediction",
          level = predlev,
          stage = stage
        )
      }
      pi_mat <- pi_mat[, c("lwr", "upr"), drop = FALSE]
      colnames(pi_mat) <- paste0("pi_", colnames(pi_mat))
      out_df <- cbind(out_df, as.data.frame(pi_mat))
    }
  }
  out_df <- tibble::as_tibble(out_df)
  if (pred_sd) {
    out_df <- add_pred_sd(out_df, object)
  }
  out_df
}
