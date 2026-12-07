#' MOSAIC2: Organises Segments of Ancestry in Chromosomes
#'
#' Models multi-way admixture events using dense haplotype data via a two-layer
#' Hidden Markov Model (Salter-Townshend and Myers 2019,
#' \doi{10.1534/genetics.119.302139}). Unlike methods requiring fixed surrogate
#' reference populations for each unseen mixing group, \pkg{MOSAIC2} infers
#' stochastic copying relationships between multiple donor reference panels and
#' latent ancestral groups, alongside mixing proportions, admixture timings
#' (via coancestry curves), recombination and mutation parameters, local
#' ancestry along chromosomes, and phase-error corrections.
#'
#' @details
#' The main entry point in interactive R sessions is \code{\link{run_mosaic}},
#' which reads phased haplotype panels (`popgenofile.chr`), population labels
#' (`sample.names`), SNP coordinates (`snpfile.chr`), and recombination maps
#' (`rates.chr`), fits the two-layer HMM via EM and re-phasing, estimates
#' local ancestry and coancestry curves, optionally computes \eqn{F_{ST}} and
#' \eqn{R_{ST}} summaries, and produces `ggplot2` diagnostic plots.
#'
#' @author Michael Salter-Townshend \email{michael.salter-townshend@@ucd.ie}
#' @references
#' Salter-Townshend, M. and Myers, S.R. (2019). Fine-Scale Inference of
#' Ancestry Segments Without Prior Knowledge of Admixing Groups.
#' \emph{Genetics}, 212(3), 869--889. \doi{10.1534/genetics.119.302139}
#'
#' @keywords internal
#' @aliases MOSAIC2-package MOSAIC2
#' @concept admixture
#' @concept local ancestry
#' @concept population genetics
#' @concept Hidden Markov Model
#'
#' @useDynLib MOSAIC2, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom parallel detectCores
#' @importFrom doParallel registerDoParallel stopImplicitCluster
#' @importFrom foreach foreach %dopar%
#' @importFrom ff ff delete
#' @importFrom compiler cmpfun
#' @importFrom cluster fanny
#' @importFrom maps map
#' @importFrom bit clone
#' @importFrom combinat permn
#' @importFrom rlang .data
#' @importFrom grid arrow unit
#' @importFrom ggplot2 aes coord_cartesian coord_quickmap element_blank element_rect element_text facet_grid facet_wrap geom_col geom_histogram geom_hline geom_line geom_point geom_polygon geom_ribbon geom_segment geom_tile geom_vline ggplot ggsave label_parsed labs map_data scale_alpha_identity scale_colour_manual scale_fill_manual scale_x_continuous scale_x_discrete scale_y_continuous scale_y_discrete scale_y_log10 theme theme_classic
#' @importFrom grDevices col2rgb dev.off pdf rainbow rgb
#' @importFrom stats approx cor cutree dist hclust optim plogis pnorm prcomp qlogis quantile rbinom rexp rgamma runif sd
#' @importFrom utils combn read.delim read.table setTxtProgressBar tail txtProgressBar write.table
#'
#' @examples
#' \donttest{
#' fpath <- system.file("extdata", package = "MOSAIC2")
#' out_dir <- tempfile("mosaic_pkg_ex_")
#' dir.create(out_dir)
#' res <- run_mosaic(
#'   target = "Moroccan",
#'   datasource = fpath,
#'   chrnos = 21:22,
#'   A = 2,
#'   NUMI = 2,
#'   MC = 2,
#'   REPS = 1,
#'   PLOT = FALSE,
#'   doFst = FALSE,
#'   resultsdir = out_dir
#' )
#' unlink(out_dir, recursive = TRUE)
#' }
"_PACKAGE"

.onUnload <- function(libpath) {
  library.dynam.unload("MOSAIC2", libpath)
}
