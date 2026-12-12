#' rvgen: Random Variable Generation by Inverse Transform and Acceptance-Rejection
#'
#' Generates random draws from non-uniform distributions using only uniform
#' random numbers from [stats::runif()], with two classical methods.
#'
#' @section Inverse-transform samplers:
#' Use these when the inverse CDF has a formula; each uniform gives one draw.
#' * [r_exp_inv()]: Exponential draws, \eqn{X = -\log(1-U)/\lambda}.
#' * [r_weibull_inv()]: Weibull draws.
#' * [r_inverse()]: draws from any distribution whose quantile function you supply.
#'
#' @section Acceptance-rejection samplers:
#' Use these when the inverse CDF has no formula. Proposals are kept with
#' probability \eqn{f(Y)/\{M g(Y)\}}, so about \eqn{M} proposals are needed per draw.
#' * [r_accept_reject()]: any bounded target density with a user-supplied proposal.
#' * [r_beta_ar()]: Beta draws with a uniform proposal and \eqn{M} computed automatically.
#'
#' Acceptance-rejection output carries diagnostics as attributes, for example
#' `attr(x, "acceptance_rate")`. See `vignette("rvgen")` for a worked example.
#'
#' @keywords internal
"_PACKAGE"
