# Reproducible analysis of regional bat–plant interaction network
# Run from repository root: source("analysis.R")
# Packages: install.packages(c("bipartite","mgcv","ggplot2","gridExtra","ppcor","vegan","igraph","ggraph","ggforce","ggrepel"))
# Full 1,000-null-network tests are computationally expensive:
# Sys.setenv(RUN_NULLS="true"); source("analysis.R")
#
# Inputs: data/compiled_matrix.csv and data/study_level_interactions.csv
# Outputs are generated into results/; do not commit generated outputs.
pkgs <- c("bipartite","mgcv","ggplot2","gridExtra","ppcor","vegan","igraph","ggraph","ggforce","ggrepel")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing)) stop("Install required R packages: ", paste(missing,collapse=", "))
dir.create("results", recursive=TRUE, showWarnings=FALSE)
# All input/output paths are relative to the repository root.
# Set RUN_NULLS=true and optionally N_NULL=10 for a quick pilot.

raw <- read.csv("data/compiled_matrix.csv",check.names=FALSE,stringsAsFactors=FALSE)
bat <- raw[[1]]
web <- as.matrix(raw[-1]); storage.mode(web) <- "numeric"
rownames(web) <- bat
stopifnot(nrow(web)==23L,ncol(web)==29L,sum(web)==736L,sum(web>0)==124L,
          all(is.finite(web)), all(web >= 0), all(web == floor(web)),
          !anyNA(web), !anyDuplicated(rownames(web)), !anyDuplicated(colnames(web)))
# Study-level source IDs and frequencies, provided in one compact file.
src <- read.csv("data/study_level_interactions.csv",stringsAsFactors=FALSE)
stopifnot(all(c("study_id","bat","plant_genus","records") %in% names(src)),
          length(unique(src$study_id))==9L,sum(src$records)==736L)
stopifnot(all(src$bat %in% rownames(web)), all(src$plant_genus %in% colnames(web)))
reconstructed <- web * 0
for (i in seq_len(nrow(src))) {
  reconstructed[src$bat[i],src$plant_genus[i]] <-
    reconstructed[src$bat[i],src$plant_genus[i]] + src$records[i]
}
stopifnot(identical(unname(web),unname(reconstructed)))
study_matrix <- function(study_id) {
  d <- src[src$study_id==study_id,,drop=FALSE]
  bats <- rownames(web)[rownames(web) %in% d$bat]
  plants <- colnames(web)[colnames(web) %in% d$plant_genus]
  m <- matrix(0,nrow=length(bats),ncol=length(plants),dimnames=list(bats,plants))
  for (i in seq_len(nrow(d))) m[d$bat[i],d$plant_genus[i]] <- d$records[i]
  m
}
# Optional: reconstruct an individual study-level matrix without saving 9 duplicates:
# study_matrix("AR001")
write.csv(data.frame(study_id=names(table(src$study_id)),
                     records=as.integer(tapply(src$records,src$study_id,sum))),
          "results/study_totals.csv",row.names=FALSE)

# 1. Network structure
nested_binary <- as.numeric(bipartite::nested(web,method="NODF"))
nested_weighted <- as.numeric(bipartite::nested(web,method="weighted NODF"))
set.seed(123)
modules <- bipartite::computeModules(web,method="DormannStrauss",steps=1e6)
Q <- as.numeric(modules@likelihood)
# module2constraints returns species modules in input matrix order:
# all row taxa (bats), followed by all column taxa (plants).
get_module_ids <- function(modules, web) {
  if (!methods::is(modules, "moduleWeb"))
    stop("modules must be a bipartite moduleWeb object.")
  taxa <- c(rownames(web), colnames(web))
  if (anyNA(taxa) || anyDuplicated(taxa))
    stop("The matrix must contain unique non-missing taxon names.")
  membership <- as.vector(bipartite::module2constraints(modules))
  if (length(membership) != length(taxa) || anyNA(membership))
    stop("Module membership does not match the interaction matrix.")
  ids <- as.integer(factor(membership))
  names(ids) <- taxa
  ids
}
taxa <- c(rownames(web), colnames(web))
module_ids <- get_module_ids(modules, web)
write.csv(data.frame(
  group=c(rep("Bats", nrow(web)), rep("Plants", ncol(web))),
  taxon=taxa, module=unname(module_ids[taxa])
), "results/module_membership.csv", row.names=FALSE)
network_stats <- data.frame(metric=c("binary_NODF","weighted_NODF","QuanBiMo_Q"),
                            value=c(nested_binary,nested_weighted,Q))
write.csv(network_stats,"results/network_metrics.csv",row.names=FALSE)

# Optional Patefield null models. Same modularity algorithm for observed/null Q.
# Defaults to OFF; do not run 1,000 costly optimisations unintentionally.
if (identical(tolower(Sys.getenv("RUN_NULLS", "false")), "true")) {
  N_null <- suppressWarnings(as.integer(Sys.getenv("N_NULL", "1000")))
  if (is.na(N_null) || N_null < 2L)
    stop("N_NULL must be an integer >= 2.")
  set.seed(456)
  null_matrices <- bipartite::nullmodel(web, N=N_null, method="r2dtable")
  wn <- vapply(null_matrices, function(x)
    as.numeric(bipartite::nested(as.matrix(x), method="weighted NODF")),
    numeric(1))

  set.seed(789)
  qn <- vapply(seq_along(null_matrices), function(i) {
    message("QuanBiMo null matrix ", i, "/", N_null)
    tryCatch(as.numeric(bipartite::computeModules(
      as.matrix(null_matrices[[i]]), method="DormannStrauss",
      steps=1e6
    )@likelihood), error=function(e) {
      warning("Modularity failed for null matrix ", i, ": ",
              conditionMessage(e))
      NA_real_
    })
  }, numeric(1))
  stat_null <- function(obs, nul, label) {
    nul <- nul[is.finite(nul)]
    if (length(nul) < 2L) stop("Too few valid null matrices for ", label)
    mu <- mean(nul)
    sig <- sd(nul)
    data.frame(
      metric=label, observed=obs, mean_null=mu, sd_null=sig,
      Z=if (sig > 0) (obs-mu)/sig else NA_real_,
      p_upper=(1+sum(nul >= obs))/(length(nul)+1),
      n_valid=length(nul), n_requested=N_null
    )
  }
  write.csv(rbind(
    stat_null(nested_weighted, wn, "weighted_NODF"),
    stat_null(Q, qn, "QuanBiMo_Q")
  ), "results/null_model_tests.csv", row.names=FALSE)
}

# Figure 2: weighted bipartite plot (bats on one side, plants on the other).
# Transposed orientation follows the manuscript figure specification.
draw_figure2 <- function() {
  matriz_inv <- t(web)
  etiquetas_plantas <- substr(rownames(matriz_inv), 1, 16)
  names(etiquetas_plantas) <- rownames(matriz_inv)
  grDevices::tiff("results/Figure2_bipartite.tiff",
                  width=3800, height=6200, res=600, compression="lzw")
  tryCatch({
    graphics::par(mar=c(.5,.5,.5,.5), xpd=TRUE)
    bipartite::plotweb(
      matriz_inv, sorting="dec", horizontal=TRUE,
      lower_labels=etiquetas_plantas,
      higher_italic=TRUE, lower_italic=TRUE,
      srt=0, text_size=.95, x_lim=c(.42,1.58),
      spacing=.25, box_size=.03, curved_links=TRUE,
      higher_color="gray", lower_color="white",
      higher_border="black", lower_border="black",
      link_color=grDevices::adjustcolor("gray30", alpha.f=.55),
      link_border="transparent", plot_axes=FALSE
    )
  }, finally=grDevices::dev.off())
}
draw_figure2()

# Figure 3: QuanBiMo modular interaction network (ggraph + ggforce).
# Reuse the observed QuanBiMo partition: do NOT call cluster_louvain().
# module_ids is reconstructed in case this block is run interactively.
if (!exists("modules", inherits=TRUE))
  stop("Object 'modules' is missing. Run the network-structure section first.")
taxa <- c(rownames(web), colnames(web))
module_ids <- get_module_ids(modules, web)
stopifnot(identical(names(module_ids), taxa),
          !anyNA(module_ids[taxa]))

# Each nonzero cell is one weighted, undirected bat–plant edge.
edges_idx <- which(web > 0, arr.ind=TRUE)
edge_table <- data.frame(
  from=rownames(web)[edges_idx[, 1]],
  to=colnames(web)[edges_idx[, 2]],
  weight=as.numeric(web[edges_idx]),
  stringsAsFactors=FALSE
)
node_table <- data.frame(
  name=taxa,
  trophic=c(rep("Bats", nrow(web)), rep("Plants", ncol(web))),
  module=factor(unname(module_ids[taxa])),
  stringsAsFactors=FALSE
)
stopifnot(!anyNA(node_table$module),
          nrow(edge_table) == sum(web > 0))
grafo <- igraph::graph_from_data_frame(
  edge_table, directed=FALSE, vertices=node_table
)
stopifnot(identical(igraph::V(grafo)$name, taxa),
          !anyNA(igraph::V(grafo)$module))
message("Number of QuanBiMo modules: ",
        nlevels(igraph::V(grafo)$module))
print(table(igraph::V(grafo)$module))

# The same layout is used for nodes, connections and module hulls.
set.seed(1)
coords <- igraph::layout_with_fr(
  grafo, weights=igraph::E(grafo)$weight
)
layout_figure3 <- ggraph::create_layout(
  grafo, layout="manual", x=coords[, 1], y=coords[, 2]
)

# User-specified six-colour palette; extend if QuanBiMo detects >6 modules.
paleta <- c("#E32D91", "#5ECCF3", "#0072B2",
            "red2", "green", "yellow")
module_levels <- levels(node_table$module)
if (length(module_levels) > length(paleta)) {
  warning("More than six modules; interpolating additional colours.")
  paleta <- grDevices::colorRampPalette(paleta)(length(module_levels))
}
colores <- setNames(paleta[seq_along(module_levels)], module_levels)

figure3 <- ggraph::ggraph(layout_figure3) +
  ggforce::geom_mark_hull(
    ggplot2::aes(x=x, y=y, group=module, fill=module),
    alpha=.30, expand=grid::unit(4, "mm"),
    color=NA, show.legend=FALSE
  ) +
  ggraph::geom_edge_link(
    ggplot2::aes(edge_alpha=weight), colour="grey45",
    show.legend=FALSE
  ) +
  ggraph::geom_node_point(
    ggplot2::aes(color=module), size=5
  ) +
  ggraph::geom_node_text(
    ggplot2::aes(label=name), repel=TRUE,
    size=4, vjust=1.5, color="black",
    fontface="italic", max.overlaps=Inf,
    show.legend=FALSE
  ) +
  ggraph::theme_graph() +
  ggplot2::scale_color_manual(values=colores, name="Modules") +
  ggplot2::scale_fill_manual(values=colores, name="Modules") +
  ggplot2::coord_fixed(clip="off") +
  ggplot2::labs(color="Modules", fill="Modules") +
  ggplot2::theme(plot.margin=ggplot2::margin(25, 35, 25, 35))

ggplot2::ggsave(
  "results/Figure3_modules.tiff", plot=figure3,
  width=12, height=10, units="in", dpi=600,
  compression="lzw", limitsize=FALSE
)

# 2. Taxon-level metrics (rows are bats; columns are plant genera)
nd <- bipartite::ND(web)
cc <- bipartite::CC(web,ignore.eval=TRUE,rescale=TRUE)
bc <- bipartite::BC(web,ignore.eval=TRUE,rescale=TRUE)
ss_b <- bipartite::strength(t(web),type="Bascompte")
ss_p <- bipartite::strength(web,type="Bascompte")
# Some bipartite releases omit names on CC/BC output; restore them by matrix order.
for (metric in c("cc", "bc")) {
  obj <- get(metric)
  if (is.null(names(obj$lower)) && length(obj$lower)==nrow(web))
    names(obj$lower) <- rownames(web)
  if (is.null(names(obj$higher)) && length(obj$higher)==ncol(web))
    names(obj$higher) <- colnames(web)
  assign(metric, obj)
}
align <- function(x,nms,label) {
  if (is.null(names(x)) || !all(nms %in% names(x)))
    stop("Missing named taxa in ",label,"; check bipartite version.")
  unname(as.numeric(x[nms]))
}
metrics <- function(nms,counts,degree,nd,cc,bc,ss) data.frame(
  Taxon=nms,Interaction_records=counts,Degree=degree,
  ND=align(nd,nms,"ND"),CC=align(cc,nms,"CC"),
  BC=align(bc,nms,"BC"),SS=align(ss,nms,"SS"))
bats <- metrics(rownames(web),rowSums(web),rowSums(web>0),
                nd$lower,cc$lower,bc$lower,ss_b)
plants <- metrics(colnames(web),colSums(web),colSums(web>0),
                  nd$higher,cc$higher,bc$higher,ss_p)
write.csv(bats,"results/bat_metrics.csv",row.names=FALSE)
write.csv(plants,"results/plant_metrics.csv",row.names=FALSE)

# 3. GAMs and reduced-fit sensitivity; k=5, Gaussian identity link, REML
fit_gam <- function(dat) mgcv::gam(SS~s(CC,k=5),data=dat,
  family=gaussian(link="identity"),method="REML")
excluded_bats <- bats$Taxon %in% c("G. longirostris","D. anderseni")
excluded_plants <- plants$Taxon == "Pilosocereus"
stopifnot(sum(excluded_bats)==2,sum(excluded_plants)==1)
models <- list(Bats_complete=fit_gam(bats),
 Bats_reduced=fit_gam(bats[!excluded_bats,,drop=FALSE]),
 Plants_complete=fit_gam(plants),
 Plants_reduced=fit_gam(plants[!excluded_plants,,drop=FALSE]))
gam_stat <- function(m,group,fit) {
  x <- summary(m)
  data.frame(group=group,fit=fit,n=nobs(m),edf=x$s.table[1,"edf"],
    F=x$s.table[1,"F"],p_value=x$s.table[1,"p-value"],
    adjusted_R2=x$r.sq,explained_deviance_percent=100*x$dev.expl)
}
s1 <- rbind(gam_stat(models$Bats_complete,"Bats","Complete"),
            gam_stat(models$Bats_reduced,"Bats","Reduced"),
            gam_stat(models$Plants_complete,"Plants","Complete"),
            gam_stat(models$Plants_reduced,"Plants","Reduced"))
write.csv(s1,"results/Table_S1_GAM.csv",row.names=FALSE)
partial <- function(d,group) {
  z <- ppcor::pcor.test(d$CC,d$SS,d$ND,method="spearman")
  data.frame(group=group,n=nrow(d),rho=z$estimate,p_value=z$p.value)
}
write.csv(rbind(partial(bats,"Bats"),partial(plants,"Plants")),
          "results/partial_spearman.csv",row.names=FALSE)
spear <- function(y,response) {
  z <- suppressWarnings(cor.test(bats$Interaction_records,y,method="spearman",exact=FALSE))
  data.frame(response=response,rho=unname(z$estimate),p_value=z$p.value)
}
write.csv(rbind(spear(bats$Degree,"Degree"),spear(bats$SS,"SS")),
          "results/record_correlations.csv",row.names=FALSE)
eligible <- rowSums(web)>=10
rare <- vegan::rarefy(web[eligible,,drop=FALSE],sample=10)
write.csv(data.frame(taxon=names(rare),expected_richness=as.numeric(rare)),
          "results/rarefaction_10_records.csv",row.names=FALSE)

# 4. Figure 4 and Figure S1 (GAMs)
pred <- function(model,d,fit) {
  new <- data.frame(CC=seq(min(d$CC),max(d$CC),length.out=200))
  p <- predict(model,newdata=new,se.fit=TRUE)
  data.frame(CC=new$CC,SS=p$fit,lwr=p$fit-1.96*p$se.fit,
             upr=p$fit+1.96*p$se.fit,fit=fit)
}
make_panel <- function(d,models,excluded,title,compare=FALSE) {
  if (compare) {
    pp <- rbind(pred(models[[1]],d,"Complete"),
      pred(models[[2]],d[!excluded,,drop=FALSE],"Reduced"))
    p <- ggplot2::ggplot(d,ggplot2::aes(CC,SS))+
      ggplot2::geom_ribbon(data=pp,ggplot2::aes(x=CC,ymin=lwr,ymax=upr,fill=fit),
                          inherit.aes=FALSE,alpha=.15)+
      ggplot2::geom_line(data=pp,ggplot2::aes(x=CC,y=SS,color=fit),
                        inherit.aes=FALSE,linewidth=1)+
      ggplot2::geom_point(size=2)+
      ggplot2::geom_point(data=d[excluded,,drop=FALSE],shape=4,size=4)
  } else {
    pp <- pred(models[[1]],d,"Complete")
    p <- ggplot2::ggplot(d,ggplot2::aes(CC,SS))+
      ggplot2::geom_ribbon(data=pp,ggplot2::aes(x=CC,ymin=lwr,ymax=upr),
                          inherit.aes=FALSE,fill="gray70",alpha=.3)+
      ggplot2::geom_line(data=pp,ggplot2::aes(x=CC,y=SS),
                        inherit.aes=FALSE,color="blue",linewidth=1)+
      ggplot2::geom_point(size=2.5)
  }
  p+ggplot2::labs(title=title,x="Closeness centrality (CC)",
                  y="Species strength (SS)")+
    ggplot2::theme_classic(base_size=13)
}
figure4 <- gridExtra::arrangeGrob(
  make_panel(bats,list(models$Bats_complete),excluded_bats,"(a) Bats"),
  make_panel(plants,list(models$Plants_complete),excluded_plants,"(b) Plants"),ncol=2)
figureS1 <- gridExtra::arrangeGrob(
  make_panel(bats,list(models$Bats_complete,models$Bats_reduced),excluded_bats,"(A) Bats",TRUE),
  make_panel(plants,list(models$Plants_complete,models$Plants_reduced),excluded_plants,"(B) Plants",TRUE),ncol=2)
ggplot2::ggsave("results/Figure4_GAM.tiff",plot=figure4,width=12,height=5.5,
                dpi=300,compression="lzw")
ggplot2::ggsave("results/Figure_S1_GAM.tiff",plot=figureS1,width=12,height=6,
                dpi=300,compression="lzw")
capture.output(sessionInfo(),file="results/sessionInfo.txt")
cat("Analysis complete. Validate results against the manuscript before publication.\n")
