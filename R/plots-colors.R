#' @title groupColors
#' @description Colours for the groups of a plot: the \link[ggsci]{pal_d3} palette for up to 10 groups and
#'  \link[pals]{glasbey} for more, named by group so that a plot of some of the groups draws each one in the same
#'  colour as a plot of all of them.
#' @param x A factor or character vector of groups (for example \code{se$Group}); a factor keeps its level order and
#'  unused levels, and a character vector is sorted as ggplot2 sorts it
#' @param palette Character specifying the \link[ggsci]{pal_d3} palette for up to 10 groups
#' @param alpha Numeric specifying the alpha
#' @return A character vector of colours named by group, one per level of \code{x}; groups past the 32 glasbey
#'  colours are grey
#' @importFrom ggsci pal_d3
#' @importFrom pals glasbey
#' @importFrom scales alpha
#' @importFrom purrr set_names
#' @importFrom magrittr %>%
#' @seealso \link{basicHeatmap}, \link{PCAplot}, \link{boxPlot}, \link{dotPlot}, \link{geneHistogram}
#' @export
#'
#' @examples
#' se0 <- augere.de::loadExampleDataset()
#' SummarizedExperiment::rowData(se0)$ID <- rownames(se0)
#' se <- tidySE(se0, group = "cell", block = "dex")
#' groupColors(se$Group)
groupColors <- function(x,
                        palette = "category20",
                        alpha = 1){
  x %>%
    as.factor() %>%
    nlevels() %>%
    {if(. > 10){
      c(pals::glasbey(), rep("grey50", .))[seq_len(.)] %>%
        scales::alpha(alpha)
    }else{
      ggsci::pal_d3(palette, alpha = alpha)(n = .)
    }} %>%
    purrr::set_names(x %>%
                       as.factor() %>%
                       levels())
}
