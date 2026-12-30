# Prediction, and delta-method limits.

#' @rdname predict.rating_curve
#' @export
predict.rc_powerlaw2 <- function(
  object,
  new_stage = NULL,
  ...,
  new_data = NULL,
  conflev = NULL,
  predlev = NULL,
  include_pred_sd = FALSE,
  new_measurement_sd = 0,
  method = method_delta()
) {
  method <- resolve_method(method)
  checkmate::assert_flag(include_pred_sd)
  rlang::check_dots_empty()
  new_stage <- in_new_data(rlang::enquo(new_stage), new_data)
  new_measurement_sd <- in_new_data(
    rlang::enquo(new_measurement_sd),
    new_data
  )
  predict_rows(
    object,
    new_stage,
    conflev,
    predlev,
    include_pred_sd,
    dry = method$name == "delta",
    new_measurement_sd = new_measurement_sd,
    compute = function(new_stage) {
      if (method$name == "boot") {
        return(boot_limits(
          object,
          new_stage = new_stage,
          conflev = conflev,
          predlev = predlev,
          pred_sd = include_pred_sd,
          settings = method
        ))
      }
      if (has_scatter(object$settings$variance)) {
        return(scatter_limits(
          object,
          new_stage,
          conflev,
          predlev,
          include_pred_sd
        ))
      }
      delta_limits_2seg(
        object,
        new_stage = new_stage,
        conflev = conflev,
        predlev = predlev,
        pred_sd = include_pred_sd
      )
    }
  )
}


#' Delta-method limits for a two-segment fit
#'
#' The `method = "delta"` back end of [predict.rc_powerlaw2()]. It
#' linearises the curve about the estimates, holding the breakpoint fixed, so
#' the band jumps at the breakpoint. Under `var_const()`, and for the
#' weighted fits behind estimated scatter, it uses [investr::predFit()];
#' under `var_prop()`, `nlspw_limits()`.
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
  predlim <- !is.null(predlev)
  conflim <- !is.null(conflev)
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
  # Prediction limits (mean uncertainty + observation scatter).
  if (predlim) {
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
  out_df <- tibble::as_tibble(out_df)
  if (pred_sd) {
    out_df <- add_pred_sd(out_df, object)
  }
  out_df
}
