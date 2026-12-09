rm(list = ls())
gc()


library(Seurat)
library(qs)
library(RANN)
library(dbscan)
library(concaveman)
library(sf)
library(ggplot2)
library(patchwork)

setwd('/data_hdd4/yuseong/cancer_aging/analysis/h.github/Fig7')

S1 = qread('data/processed_S1.qs')
S2 = qread('data/processed_S2.qs')



pal_ct = c(Bcell = '#FB9A99', T.NKcell = '#FDBF6F', Myeloid = '#A6CEE3', Fibroblast = '#33A02C', PlasmaCell = '#B2DF8A', Endothelial = '#1F78B4', MuscleCell = '#FF7F00',
           sen_endothelial = '#000000', sen_malignant = '#FF3030', non_malignant = '#FFE4C4', malignant = '#6A5ACD')


pdf("figures/Fig7a_Xenium_image.pdf", width = 12, height = 4)
ImageDimPlot(S1, group.by = 'first_type', cells = colnames(S1)[!is.na(S1$first_type)],
             cols = pal_ct, dark.background = F, flip_xy = F) + 
  ImageDimPlot(S2, group.by = 'first_type', cells = colnames(S2)[!is.na(S2$first_type)],
               cols = pal_ct, dark.background = F, flip_xy = F)
dev.off()


# ---------------- 1. Tumor edge ----------------
# malignant cells -> dbscan clusters (eps = 90th percentile of 5th-nearest-neighbor distance) -> concave hull per cluster -> union
# edge_dist = distance from each cell to the tumor outline (um); inside tumor +, outside -
add_tumor_edge = function(obj) {
  m = obj@meta.data
  xy = as.matrix(m[, c('x_centroid', 'y_centroid')])
  xt = xy[which(m$first_type == 'malignant'), ]
  eps = quantile(nn2(xt, xt, k = 6)$nn.dists[, 6], 0.9)
  cl = dbscan(xt, eps = eps, minPts = 5)$cluster
  hull = lapply(setdiff(unique(cl), 0), function(k) { h = concaveman(xt[cl == k, ]); st_polygon(list(rbind(h, h[1, ]))) })
  tumor = st_union(st_collection_extract(st_make_valid(st_sfc(hull)), 'POLYGON'))
  pts = st_as_sf(as.data.frame(xy), coords = 1:2)
  d = as.numeric(st_distance(pts, st_boundary(tumor)))
  obj$edge_dist = ifelse(lengths(st_intersects(pts, tumor)) > 0, d, -d)
  obj@misc$tumor = tumor
  obj
}

# ---------------- 2. Peritumoral band test (band = 0-w um outside the tumor edge) ----------------
# band enrichment : fraction of cells in band, sen_malignant vs malignant / sen_endothelial vs Endothelial (one-sided Fisher's exact test)
# co-localization  : sen_malignant - sen_endothelial pairs within r um in band (A all-label permutation / B within-lineage permutation)
perm_p = function(obs, null) (sum(null >= obs) + 1) / (length(null) + 1)

sen_band_test = function(obj, w = 75, r = 30, n = 1000) {
  set.seed(0)
  m = obj@meta.data[!is.na(obj$first_type), ]
  ct = as.character(m$first_type)
  band = m$edge_dist <= 0 & m$edge_dist >= -w
  enrich = function(sen, base) {
    x = ct %in% c(sen, base); b = band[x]; s = ct[x] == sen
    c(sen = mean(b[s]), base = mean(b[!s]), ratio = mean(b[s]) / mean(b[!s]),
      p = fisher.test(table(s, b), alternative = 'greater')$p.value)
  }
  lab = ct[band]
  nb = frNN(as.matrix(m[band, c('x_centroid', 'y_centroid')]), eps = r)$id
  i = rep(seq_along(nb), lengths(nb)); j = unlist(nb)
  pairs = function(L) sum(L[i] == 'sen_malignant' & L[j] == 'sen_endothelial')
  mal = which(lab %in% c('malignant', 'sen_malignant')); endo = which(lab %in% c('Endothelial', 'sen_endothelial'))
  obs = pairs(lab)
  nullA = replicate(n, pairs(sample(lab)))
  nullB = replicate(n, { L = lab; L[mal] = sample(L[mal]); L[endo] = sample(L[endo]); pairs(L) })
  list(malignant = enrich('sen_malignant', 'malignant'), endothelial = enrich('sen_endothelial', 'Endothelial'),
       pairs = c(pairs = obs, ratio_A = obs / mean(nullA), p_A = perm_p(obs, nullA), ratio_B = obs / mean(nullB), p_B = perm_p(obs, nullB)),
       nullA = nullA, nullB = nullB, w = w)
}

S1 = add_tumor_edge(S1)
S2 = add_tumor_edge(S2)
W = 75     # main band width (um)
# W = 50   # Supple
# W = 100  # Supple
B1 = sen_band_test(S1, w = W)
B2 = sen_band_test(S2, w = W)



# ---------------- 3. Figures ----------------
cols = c(other = 'grey75', malignant = '#6A5ACD', Endothelial = '#1F78B4', sen_endothelial = '#000000', sen_malignant = '#FF3030')
labs_ct = c(other = 'Other', malignant = 'Malignant', Endothelial = 'Endothelial', sen_endothelial = 'Sen_Endothelial', sen_malignant = 'Sen_Malignant')

fig_map = function(obj, w, title) {
  ct = as.character(obj$first_type); ct[!ct %in% names(cols)] = 'other'
  df = data.frame(x = obj$x_centroid, y = obj$y_centroid, ct = factor(ct, names(cols)))
  line = function(g) { k = as.data.frame(st_coordinates(st_boundary(g))); k$id = paste(k$L1, k$L2); k }
  ggplot(df[order(df$ct), ], aes(x, y)) + ggrastr::rasterise(geom_point(aes(colour = ct), size = 0.3), dpi = 600) +
    geom_path(data = line(st_buffer(obj@misc$tumor, w)), aes(X, Y, group = id), colour = '#8B4513', linewidth = 0.7) +
    geom_path(data = line(obj@misc$tumor), aes(X, Y, group = id), colour = 'black', linewidth = 0.4) +
    scale_colour_manual(values = cols, labels = labs_ct) + coord_equal() + theme_classic() +
    labs(title = title, subtitle = paste0('Black = tumor edge, brown = ', w, ' um outside'), colour = NULL) +
    guides(colour = guide_legend(override.aes = list(size = 3)))
}

ptxt = function(p) ifelse(p < 0.001, sprintf('p = %.1e', p), sprintf('p = %.3f', p))

fig_band = function(B, title) {
  df = data.frame(lin = rep(c('mal', 'endo'), each = 2), ct = c('sen_malignant', 'malignant', 'sen_endothelial', 'Endothelial'),
                  frac = 100 * c(B$malignant[1:2], B$endothelial[1:2]))
  df$ct = factor(df$ct, df$ct); df$lin = factor(df$lin, c('mal', 'endo'))
  pv = data.frame(lin = factor(c('mal', 'endo'), c('mal', 'endo')), group1 = c('sen_malignant', 'sen_endothelial'), group2 = c('malignant', 'Endothelial'),
                  p = ptxt(c(B$malignant['p'], B$endothelial['p'])), y.position = 100 * c(max(B$malignant[1:2]), max(B$endothelial[1:2])) + 5)
  ggplot(df, aes(ct, frac)) + geom_col(aes(fill = ct), width = 0.6) + facet_wrap(~ lin, scales = 'free_x') +
    ggpubr::stat_pvalue_manual(pv, label = 'p', tip.length = 0.01) +
    scale_fill_manual(values = cols, guide = 'none') + scale_x_discrete(labels = labs_ct) +
    scale_y_continuous(expand = expansion(c(0, 0.1))) +
    theme_classic() + theme(strip.text = element_blank(), strip.background = element_blank()) +
    labs(title = title, x = NULL, y = 'Cells in peritumoral band (%)')
}


# pdf("figures/Fig7b_Border_image.pdf", width = 12, height = 4)
# fig_map(S1, W, 'S1') + fig_map(S2, W, 'S2') + plot_layout(guides = 'collect')
# dev.off()


pdf("figures/Fig7b_Border_Sen_proportion.pdf", width = 8, height = 4)
fig_band(B1, 'S1') + fig_band(B2, 'S2')
dev.off()

# Supplementary: same border figures with 50 / 100 um bands
for (w in c(50, 100)) {
  b1 = sen_band_test(S1, w = w); b2 = sen_band_test(S2, w = w)
  pdf(paste0('/home/seokjune96/HNSCC/Figure/S_Border_', w, 'um.pdf'), width = 12, height = 8)
  print((fig_map(S1, w, 'S1') + fig_map(S2, w, 'S2') + plot_layout(guides = 'collect')) /
        (fig_band(b1, paste0('S1 (', w, ' um)')) + fig_band(b2, paste0('S2 (', w, ' um)'))))
  dev.off()
}


# ---------------- ROI: manually chosen zoom windows (data coordinates: x = x_centroid, y = y_centroid; Crop() takes them swapped) ----------------
roi1 = data.frame(id = c('R1', 'R2'), xmin = c(1700, 2100), xmax = c(1900, 2300), ymin = c(2200, 2000), ymax = c(2400, 2200))
roi2 = data.frame(id = c('R1', 'R2'), xmin = c(1250, 1600), xmax = c(1450, 1800), ymin = c(2500, 2100), ymax = c(2700, 2300))
fig_roi = function(obj, w, title, roi) fig_map(obj, w, title) +
  geom_rect(data = roi, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), inherit.aes = FALSE, fill = NA, colour = '#00E000', linewidth = 0.5) +
  geom_text(data = roi, aes(x = xmin, y = ymax, label = id), inherit.aes = FALSE, colour = '#00E000', hjust = 0, vjust = -0.4, size = 3)

pdf("figures/Fig7b_Border_image.pdf", width = 12, height = 4)
fig_roi(S1, W, 'S1', roi1[1,]) + fig_roi(S2, W, 'S2', roi2[1,]) + plot_layout(guides = 'collect')
dev.off()


S1_cropped.coords1 = Crop(S1[["fov"]], y = c(1700,1900), x = c(2200,2400), coords = "plot")
S1[["zoom1"]] = S1_cropped.coords1
DefaultBoundary(S1[["zoom1"]]) = "segmentation"
S1_cropped.coords2 = Crop(S1[["fov"]], y = c(2100,2300), x = c(2000,2200), coords = "plot")
S1[["zoom2"]] = S1_cropped.coords2
DefaultBoundary(S1[["zoom2"]]) = "segmentation"

S2_cropped.coords1 = Crop(S2[["fov"]], y = c(1250,1450), x = c(2500,2700), coords = "plot")
S2[["zoom1"]] = S2_cropped.coords1
DefaultBoundary(S2[["zoom1"]]) = "segmentation"
S2_cropped.coords2 = Crop(S2[["fov"]], y = c(1600,1800), x = c(2100,2300), coords = "plot")
S2[["zoom2"]] = S2_cropped.coords2
DefaultBoundary(S2[["zoom2"]]) = "segmentation"


fig_zoom = function(obj, fov) {
  ct = as.character(obj$first_type); ct[!is.na(ct) & !ct %in% names(cols)] = 'other'; obj$ct5 = factor(ct, names(cols))
  ImageDimPlot(obj, fov = fov, cells = colnames(obj)[!is.na(ct)], group.by = 'ct5', cols = cols, dark.background = F, flip_xy = F) +
    scale_fill_manual(values = cols, guide = 'none')
}

pdf("figures/Fig7b_Xenium_image_zoom.pdf", width = 8, height = 4)
fig_zoom(S1, 'zoom1') + fig_zoom(S2, 'zoom1')
dev.off()



# ---------------- Sen_Malignant + Sen_Endothelial density maps (2D contour + 3D surface; Cancer Cell 2025 Fig. 4C style) ----------------
# density = number of sen cells per bin x bin um square (paper: numpy histogram2d, 120 um grid); tumor edge (black) and w um outside (brown) overlaid
dens_pal = c('#D9F0D3', '#A6D96A', '#FFFFBF', '#FDAE61', '#D7191C')
dens_grid = function(obj, bin = 120, types = c('sen_malignant', 'sen_endothelial')) {
  m = obj@meta.data[!is.na(obj$first_type), ]; s = m[m$first_type %in% types, ]
  bx = seq(floor(min(m$x_centroid) / bin) * bin, ceiling(max(m$x_centroid) / bin) * bin, bin); by = seq(floor(min(m$y_centroid) / bin) * bin, ceiling(max(m$y_centroid) / bin) * bin, bin)
  z = unclass(table(cut(s$x_centroid, bx, include.lowest = TRUE), cut(s$y_centroid, by, include.lowest = TRUE)))
  list(x = head(bx, -1) + bin / 2, y = head(by, -1) + bin / 2, z = matrix(as.numeric(z), nrow(z)))   # z: rows = x, cols = y
}
edge_df = function(g) { k = as.data.frame(st_coordinates(st_boundary(g))); k$id = paste(k$L1, k$L2); k }

fig_dens2d = function(obj, w, title, bin = 120, nlev = 8) {
  g = dens_grid(obj, bin); df = expand.grid(x = g$x, y = g$y); df$z = as.vector(g$z)
  ggplot(df, aes(x, y)) + geom_contour_filled(aes(z = z), bins = nlev) + scale_fill_manual(values = colorRampPalette(dens_pal)(nlev), name = paste0('Sen cells / ', bin, ' um bin')) +
    geom_path(data = edge_df(st_buffer(obj@misc$tumor, w)), aes(X, Y, group = id), colour = '#8B4513', linewidth = 0.7) +
    geom_path(data = edge_df(obj@misc$tumor), aes(X, Y, group = id), colour = 'black', linewidth = 0.4) +
    coord_equal(expand = FALSE) + theme_classic() + labs(title = title, subtitle = 'Sen_Malignant + Sen_Endothelial density', x = 'x (um)', y = 'y (um)')
}

fig_dens3d = function(obj, w, title, bin = 120) {
  g = dens_grid(obj, bin); z = t(g$z); zmax = max(z); z0 = -1.5 * zmax   # plotly surface: rows = y, cols = x; floor map drawn well below (z0) so it is not hidden
  cs = lapply(seq_along(dens_pal), function(i) list((i - 1) / (length(dens_pal) - 1), dens_pal[i]))
  path3d = function(k) do.call(rbind, lapply(split(k[, c('X', 'Y')], k$id), function(d) rbind(d, NA)))
  e1 = path3d(edge_df(obj@misc$tumor)); e2 = path3d(edge_df(st_buffer(obj@misc$tumor, w)))
  plotly::plot_ly() |>
    plotly::add_surface(x = g$x, y = g$y, z = z, colorscale = cs, cmin = 0, cmax = zmax, opacity = 0.85, colorbar = list(title = paste0('Sen cells /<br>', bin, ' um bin'))) |>
    plotly::add_surface(x = g$x, y = g$y, z = matrix(z0, nrow(z), ncol(z)), surfacecolor = z, colorscale = cs, cmin = 0, cmax = zmax, showscale = FALSE) |>
    plotly::add_trace(type = 'scatter3d', mode = 'lines', x = e2$X, y = e2$Y, z = rep(z0, nrow(e2)), line = list(color = '#8B4513', width = 3), name = paste0(w, ' um outside')) |>
    plotly::add_trace(type = 'scatter3d', mode = 'lines', x = e1$X, y = e1$Y, z = rep(z0, nrow(e1)), line = list(color = 'black', width = 3), name = 'tumor edge') |>
    plotly::layout(title = title, scene = list(aspectmode = 'manual', aspectratio = list(x = 1, y = diff(range(g$y)) / diff(range(g$x)), z = 0.9), camera = list(eye = list(x = 1.3, y = -1.3, z = 1.1)),
                                               xaxis = list(title = 'x (um)'), yaxis = list(title = 'y (um)'), zaxis = list(title = 'Sen density', range = c(z0, zmax), tickvals = pretty(c(0, zmax)))))
}


pdf("figures/Fig7c_SEN_density.pdf", width = 8, height = 4)
fig_dens2d(S1, W, 'S1') + fig_dens2d(S2, W, 'S2')
dev.off()



####################################################################################################

# ---------------- 4. Contact test in the peritumoral band (Gabriel graph) ----------------
# neighbours: Gabriel graph of band cells (Delaunay edge kept only if no other cell lies in the circle with the edge as diameter; no length cap)
# null C: shuffle the 4 labels among malignant + endothelial cells in the band (other cell types fixed), 10,000 permutations
gabriel_test = function(obj, w = W, n = 10000) {
  m = obj@meta.data[!is.na(obj$first_type) & obj$edge_dist <= 0 & obj$edge_dist >= -w, ]
  ct = as.character(m$first_type); xy = as.matrix(m[, c('x_centroid', 'y_centroid')])
  dd = deldir::deldir(xy[, 1], xy[, 2])$delsgs; len = sqrt((dd$x1 - dd$x2)^2 + (dd$y1 - dd$y2)^2)
  dd = dd[nn2(xy, cbind((dd$x1 + dd$x2) / 2, (dd$y1 + dd$y2) / 2), k = 1)$nn.dists[, 1] >= len / 2 * (1 - 1e-6), ]
  e = rbind(cbind(dd$ind1, dd$ind2), cbind(dd$ind2, dd$ind1))
  cb = data.frame(a = c('sen_malignant', 'sen_malignant', 'malignant', 'malignant'), b = c('sen_endothelial', 'Endothelial', 'sen_endothelial', 'Endothelial'))
  cnt = function(L) mapply(function(a, b) sum(L[e[, 1]] == a & L[e[, 2]] == b), cb$a, cb$b)
  me = which(ct %in% c(cb$a, cb$b))
  obs = cnt(ct); set.seed(0); null = replicate(n, { L = ct; L[me] = L[me][sample.int(length(me))]; cnt(L) })
  pair = paste0(c('Sen_Mal', 'Sen_Mal', 'Mal', 'Mal'), '-', c('Sen_Endo', 'Endo', 'Sen_Endo', 'Endo'))
  list(res = data.frame(pair, obs, exp = rowMeans(null), ratio = obs / rowMeans(null), p = sapply(1:4, function(k) perm_p(obs[k], null[k, ]))),
       null = data.frame(pair = rep(pair, n), count = as.vector(null)))
}

G1 = gabriel_test(S1)
G2 = gabriel_test(S2)


# grey = null counts; black dashed = p = 0.05 cutoff (95th percentile of null); red dashed = observed
perm_panel = function(G, k, title) {
  r = G$res[k, ]; v = G$null$count[G$null$pair == r$pair]
  lab = sprintf('obs = %d\nratio = %.2f\n%s', r$obs, r$ratio, ifelse(r$p < 0.001, 'p < 0.001', sprintf('p = %.3f', r$p)))
  ggplot(data.frame(v), aes(v)) + geom_histogram(binwidth = max(1, round(diff(range(v)) / 25)), center = 0, fill = 'grey80', colour = 'grey30', linewidth = 0.3) +
    geom_vline(xintercept = quantile(v, 0.95), colour = 'black', linetype = 'dashed', linewidth = 0.7) +
    geom_vline(xintercept = r$obs, colour = 'red', linetype = 'dashed', linewidth = 0.8) +
    annotate('text', x = Inf, y = Inf, label = lab, hjust = 1.05, vjust = 1.2, size = 3) +
    expand_limits(x = r$obs) + theme_test() + labs(title = title, x = 'Number of contact pairs', y = 'Frequency')
}
fig_perm_main = perm_panel(G1, 1, 'S1: Sen_Mal-Sen_Endo') | perm_panel(G2, 1, 'S2: Sen_Mal-Sen_Endo')
fig_perm_ctrl = wrap_plots(unlist(lapply(2:4, function(k) list(perm_panel(G1, k, paste0('S1: ', G1$res$pair[k])),
                                                             perm_panel(G2, k, paste0('S2: ', G2$res$pair[k])))), recursive = FALSE), nrow = 1)

pdf("figures/Fig7e_Sen_mal_endo_permutation.pdf", width = 8, height = 4)
fig_perm_main
dev.off()

pdf("figures/FigS7c_other_mal_endo_permutation.pdf", width = 24, height = 4)
fig_perm_ctrl
dev.off()

####################################################################################################
# ---------------- 5. Pathway activity of cells touching senescent cells (whole tissue, Gabriel) ----------------
gs = qread('geneset.qs')
sets = list(malignant = gs[c('EMT', 'INVASIVE', 'METASTASIS')], Endothelial = gs[c('PERM', 'POS_REG_CELL_CELL_ADHESION', 'REG_CELLULAR_RESPONSE_TO_OXIDATIVE_STRESS')])

rna_expr = function(obj, gsm, cells) {
  f = file.path('/data2/HNSCC/imputation/tangram', paste0(gsm, '_tangram.h5ad'))
  tg = rhdf5::h5read(f, 'X', index = list(NULL, match(cells, as.character(rhdf5::h5read(f, 'obs/_index')))))
  rownames(tg) = as.character(rhdf5::h5read(f, 'var/_index'))
  xen = as.matrix(GetAssayData(obj, assay = 'Xenium', layer = 'counts')[, cells])
  lognorm = function(m, total) log1p(t(t(m) / pmax(total, 1e-12)) * 1e4)
  x = rbind(lognorm(xen, colSums(xen)), lognorm(tg[!rownames(tg) %in% rownames(xen), ], colSums(tg))); colnames(x) = cells; x
}

path_score = function(obj, gsm) {
  m = obj@meta.data[!is.na(obj$first_type), ]; ct = as.character(m$first_type); xy = as.matrix(m[, c('x_centroid', 'y_centroid')])
  dd = deldir::deldir(xy[, 1], xy[, 2])$delsgs; len = sqrt((dd$x1 - dd$x2)^2 + (dd$y1 - dd$y2)^2)
  dd = dd[nn2(xy, cbind((dd$x1 + dd$x2) / 2, (dd$y1 + dd$y2) / 2), k = 1)$nn.dists[, 1] >= len / 2 * (1 - 1e-6), ]
  e = rbind(cbind(dd$ind1, dd$ind2), cbind(dd$ind2, dd$ind1))
  near = unique(e[ct[e[, 2]] %in% c('sen_malignant', 'sen_endothelial'), 1])
  do.call(rbind, lapply(names(sets), function(L) {
    idx = which(ct == L); cells = rownames(m)[idx]
    sc = GSVA::gsva(GSVA::gsvaParam(rna_expr(obj, gsm, cells), sets[[L]], minSize = 2, kcdf = 'none'), verbose = FALSE)
    data.frame(type = L, set = rep(rownames(sc), each = ncol(sc)), score = as.vector(t(sc)),
               group = factor(ifelse(rep(idx, nrow(sc)) %in% near, 'Near', 'Far'), c('Far', 'Near')))
  }))
}

P = rbind(cbind(path_score(S1, 'GSM9054483'), sample = 'S1'), cbind(path_score(S2, 'GSM9054484'), sample = 'S2'))
P_test = do.call(rbind, lapply(split(P, list(P$sample, P$type, P$set), drop = TRUE), function(d) {
  t = t.test(score ~ group, d)
  data.frame(sample = d$sample[1], type = d$type[1], set = d$set[1], n_proximal = sum(d$group == 'Proximal'), n_distal = sum(d$group == 'Distal'),
             diff = diff(t$estimate)[[1]], p = t$p.value) }))

strwrap_lab = function(x) sapply(gsub('_', ' ', x), function(s) paste(strwrap(s, 22), collapse = '\n'))
fig_path = function(L) {
  pal = if (L == 'malignant') c(Far = '#FCBBA1', Near = '#A50F15') else c(Far = '#9ECAE1', Near = '#08306B')
  d = P[P$type == L, ]; d$set = factor(d$set, c('EMT', 'INVASIVE', 'METASTASIS', 'REG_CELLULAR_RESPONSE_TO_OXIDATIVE_STRESS', 'PERM', 'POS_REG_CELL_CELL_ADHESION')); d$group = factor(d$group, c('Near', 'Far'))
  ggplot(d, aes(group, score, fill = group)) + geom_violin(scale = 'width', trim = TRUE) +
    geom_boxplot(width = 0.15, outlier.shape = NA, fill = 'white') +
    ggpubr::stat_compare_means(comparisons = list(c('Far', 'Near')), method = 't.test', label = 'p.format', size = 3.2) +
    facet_grid(sample ~ set, scales = 'free_y', labeller = labeller(set = function(x) strwrap_lab(x))) + scale_y_continuous(expand = expansion(c(0.05, 0.12))) +
    scale_fill_manual(values = pal, guide = 'none') +
    theme_test() + labs(title = paste0(labs_ct[L], ': proximal vs distal to senescent cells (t-test)'), x = NULL, y = 'GSVA score')
}

pdf("figures/Fig7f_proximal_distal_pathway.pdf", width = 15, height = 6)
fig_path('malignant') + fig_path('Endothelial')
dev.off()


####################################################################################################
# ---------------- 6. F0-F4 fibroblast subtypes in fibroblasts touching senescent cells (Gabriel) ----------------
# proximal = Gabriel neighbour of Sen_Malignant / Sen_Endothelial (same as section 5), distal = other fibroblasts; RNA = Xenium + Tangram (rna_expr)
ref = qread('/data2/HNSCC/patient_seurat_fibroblast_subclusters.qs'); Idents(ref) = 'Fibroblast_sub'
fcols = c(F0 = '#EEDD82', F1 = '#96CDCD', F2 = '#EE799F', F3 = '#66CDAA', F4 = '#83B366')
# markers: FindAllMarkers on scRNA fibroblasts (only.pos, log2FC > 0.25, min.pct 0.1, adj p < 0.05), top 100 per subtype by log2FC (union)
# each fibroblast -> subtype whose scRNA mean profile (over those genes) has the highest Pearson correlation with its RNA (Xenium + Tangram)
fmk = FindAllMarkers(ref, only.pos = TRUE, logfc.threshold = 0.25, min.pct = 0.1, verbose = FALSE); fmk = fmk[fmk$p_val_adj < 0.05, ]
fgenes = unique(unlist(lapply(split(fmk, as.character(fmk$cluster)), function(d) head(d$gene[order(-d$avg_log2FC)], 100))))
fcen = sapply(split(colnames(ref), ref$Fibroblast_sub), function(cc) Matrix::rowMeans(GetAssayData(ref, layer = 'data')[fgenes, cc]))
f2_sig = head(with(fmk[fmk$cluster == 'F2' & fmk$pct.1 >= 0.2, ], gene[order(-avg_log2FC)]), 50)   # scRNA F2 (iCAF) signature: top 50 F2 markers
fib_sets = list(iCAF_signature = f2_sig)                                                                # GSVA (kcdf = 'none') per fibroblast
icaf_genes = c('IL6', 'CXCL1', 'CXCL12', 'CCL2', 'IL11', 'C3', 'HAS1', 'PDGFRA')

fib_prox = function(obj, gsm) {
  m = obj@meta.data[!is.na(obj$first_type), ]; ct = as.character(m$first_type); xy = as.matrix(m[, c('x_centroid', 'y_centroid')])
  dd = deldir::deldir(xy[, 1], xy[, 2])$delsgs; len = sqrt((dd$x1 - dd$x2)^2 + (dd$y1 - dd$y2)^2)
  dd = dd[nn2(xy, cbind((dd$x1 + dd$x2) / 2, (dd$y1 + dd$y2) / 2), k = 1)$nn.dists[, 1] >= len / 2 * (1 - 1e-6), ]
  e = rbind(cbind(dd$ind1, dd$ind2), cbind(dd$ind2, dd$ind1)); near = unique(e[ct[e[, 2]] %in% c('sen_malignant', 'sen_endothelial'), 1])
  idx = which(ct == 'Fibroblast'); cells = rownames(m)[idx]; x = rna_expr(obj, gsm, cells); gg = intersect(fgenes, rownames(x))
  sc = GSVA::gsva(GSVA::gsvaParam(x, fib_sets, minSize = 2, kcdf = 'none'), verbose = FALSE)
  data.frame(cell = cells, group = factor(ifelse(idx %in% near, 'Proximal', 'Distal'), c('Proximal', 'Distal')),
             subtype = colnames(fcen)[max.col(cor(x[gg, ], fcen[gg, ], method = 'pearson'), ties.method = 'first')],
             border = abs(m$edge_dist[idx]) <= W, t(sc), t(x[intersect(icaf_genes, rownames(x)), ]), check.names = FALSE)   # border = within W um of the tumor edge
}
FP = rbind(cbind(fib_prox(S1, 'GSM9054483'), sample = 'S1'), cbind(fib_prox(S2, 'GSM9054484'), sample = 'S2'))
FP$subtype = factor(FP$subtype, names(fcols))
fisher_sub = function(D) do.call(rbind, lapply(split(D, D$sample), function(d) do.call(rbind, lapply(levels(droplevels(d$subtype)), function(f) {
  tab = table(d$group, d$subtype == f)[, c('TRUE', 'FALSE')]; fi = fisher.test(tab)
  data.frame(sample = d$sample[1], subtype = f, proximal_pct = 100 * tab[1, 1] / sum(tab[1, ]), distal_pct = 100 * tab[2, 1] / sum(tab[2, ]), OR = fi$estimate[[1]], p = fi$p.value) }))))
FP_test = fisher_sub(FP)


fsc = do.call(rbind, lapply(c('CXCL1', 'IL6', 'iCAF_signature'), function(s) data.frame(sample = FP$sample, group = FP$group, set = s, score = FP[[s]])))   # CXCL1 / IL6 = RNA expression, iCAF_signature = GSVA
fsc$set = factor(fsc$set, c('CXCL1', 'IL6', 'iCAF_signature'))
fig_fscore = ggplot(fsc, aes(group, score, fill = group)) + geom_violin(scale = 'width', trim = TRUE) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = 'white') +
  ggpubr::stat_compare_means(comparisons = list(c('Proximal', 'Distal')), method = 't.test', label = 'p.format', size = 3.2) +
  facet_wrap(sample ~ set, scales = 'free_y', ncol = 3, labeller = labeller(set = c(CXCL1 = 'CXCL1', IL6 = 'IL6', iCAF_signature = 'iCAF signature'), .multi_line = FALSE)) +   # own y range per panel
  scale_y_continuous(expand = expansion(c(0.05, 0.12))) + scale_fill_manual(values = c(Proximal = '#B03A5B', Distal = '#F9D0DC'), guide = 'none') +
  theme_test() + labs(title = 'Fibroblasts: proximal vs distal to senescent cells (t-test)', x = NULL, y = 'RNA expression (CXCL1, IL6) / GSVA score (signature)')
pdf("figures/Fig7g_proximal_distal_iCAF.pdf", width = 8, height = 6)
fig_fscore
dev.off()

fig_fsankey = function(FP, FP_test, title = 'Fibroblast subtypes: proximal vs distal to senescent cells (Gabriel)', bw = 0.45, lab_min = 3) {
  stack = rev(c('F2', 'F1', 'F4', 'F0', 'F3'))   # bottom -> top
  cp = as.data.frame(table(sample = FP$sample, group = FP$group, subtype = factor(FP$subtype, stack)))
  cp = do.call(rbind, lapply(split(cp, list(cp$sample, cp$group)), function(d) { d$pct = 100 * d$Freq / sum(d$Freq); d$ymax = cumsum(d$pct); d$ymin = d$ymax - d$pct; d }))
  cp = cp[cp$Freq > 0, ]; cp$x = as.numeric(cp$group)
  fl = do.call(rbind, lapply(split(cp, list(cp$sample, cp$subtype), drop = TRUE), function(d) { if (nrow(d) < 2) return(NULL); a = d[d$x == 1, ]; b = d[d$x == 2, ]
    data.frame(sample = a$sample, subtype = a$subtype, x = c(1 + bw / 2, 2 - bw / 2, 2 - bw / 2, 1 + bw / 2), y = c(a$ymin, b$ymin, b$ymax, a$ymax),
               ymid = (a$ymin + a$ymax + b$ymin + b$ymax) / 4, ydist = (b$ymin + b$ymax) / 2, big = min(a$pct, b$pct) >= lab_min) }))
  pl = unique(fl[, c('sample', 'subtype', 'ymid', 'ydist', 'big')]); pl = merge(pl, FP_test, by = c('sample', 'subtype'))
  pl$lab = ifelse(pl$p < 0.001, sprintf('p = %.1e', pl$p), sprintf('p = %.3f', pl$p))
  pl$lab = ifelse(pl$big, pl$lab, paste0(pl$subtype, ' ', pl$lab))
  pl$x = ifelse(pl$big, 1.5, 2 + bw / 2 + 0.04); pl$hj = ifelse(pl$big, 0.5, 0)
  small = pl[!pl$big, ]; if (nrow(small)) { small = small[order(small$sample, small$ydist), ]; small$ymid = ave(small$ydist, small$sample, FUN = function(v) v[1] + 4 * (seq_along(v) - 1)) }
  pl = rbind(pl[pl$big, ], small)
  ggplot() + geom_polygon(data = fl, aes(x, y, group = interaction(sample, subtype), fill = subtype), alpha = 0.35) +
    geom_rect(data = cp, aes(xmin = x - bw / 2, xmax = x + bw / 2, ymin = ymin, ymax = ymax, fill = subtype), colour = 'white', linewidth = 0.2) +
    geom_text(data = cp[cp$pct >= lab_min, ], aes(x, (ymin + ymax) / 2, label = sprintf('%.1f%%', pct)), colour = 'white', fontface = 'bold', size = 3) +
    geom_text(data = pl, aes(x, ymid, label = lab, hjust = hj), size = 2.8) +
    facet_wrap(~ sample) + scale_fill_manual(values = fcols, breaks = names(fcols)[names(fcols) %in% cp$subtype]) +
    scale_x_continuous(breaks = 1:2, labels = levels(FP$group), limits = c(0.6, 2.9)) + scale_y_continuous(expand = c(0, 0)) +
    theme_classic() + labs(x = NULL, y = '% of fibroblasts', fill = NULL, title = title, subtitle = "Fisher's exact test per subtype")
}
pdf("figures/Fig7h_proximal_distal_iCAF_sankey.pdf", width = 8, height = 6)
fig_fsankey(FP, FP_test)
dev.off()

####################################################################################################
edge = do.call(rbind, lapply(list(S1 = S1, S2 = S2), function(o) data.frame(cell = colnames(o), edge_dist = o$edge_dist)))
edge$sample = sub('\\..*', '', rownames(edge)); ed = edge$edge_dist[match(paste(FP$sample, FP$cell), paste(edge$sample, edge$cell))]
FB = FP; FB$group = factor(ifelse(ed <= 0 & ed >= -W, 'Band', 'Other'), c('Band', 'Other'))   # group replaced: Band vs Other
table(FB$sample, FB$group)
FB_test = fisher_sub(FB)   # proximal_pct / distal_pct columns here = band_pct / other_pct

fsc_b = do.call(rbind, lapply(c('CXCL1', 'IL6', 'iCAF_signature'), function(s) data.frame(sample = FB$sample, group = FB$group, set = s, score = FB[[s]])))
fsc_b$set = factor(fsc_b$set, c('CXCL1', 'IL6', 'iCAF_signature'))
fig_fscore_band = ggplot(fsc_b, aes(group, score, fill = group)) + geom_violin(scale = 'width', trim = TRUE) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = 'white') +
  ggpubr::stat_compare_means(comparisons = list(c('Band', 'Other')), method = 't.test', label = 'p.format', size = 3.2) +
  facet_wrap(sample ~ set, scales = 'free_y', ncol = 3, labeller = labeller(set = c(CXCL1 = 'CXCL1', IL6 = 'IL6', iCAF_signature = 'iCAF signature'), .multi_line = FALSE)) +
  scale_y_continuous(expand = expansion(c(0.05, 0.12))) + scale_fill_manual(values = c(Band = '#B03A5B', Other = '#F9D0DC'), guide = 'none') +
  theme_test() + labs(title = paste0('Fibroblasts: band (0-', W, ' um outside tumor edge) vs other (t-test)'), x = NULL, y = 'RNA expression (CXCL1, IL6) / GSVA score (signature)')
pdf("figures/FigS7d_Border_iCAF.pdf", width = 8, height = 6)
fig_fscore_band
dev.off()

pdf("figures/FigS7e_Border_iCAF_sankey.pdf", width = 8, height = 6)
fig_fsankey(FB, FB_test, title = paste0('Fibroblast subtypes: band (0-', W, ' um outside tumor edge) vs other'))
dev.off()
