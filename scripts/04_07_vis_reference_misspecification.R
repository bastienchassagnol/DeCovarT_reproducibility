# Rscript --no-save --no-restore scripts/04_07_vis_reference_misspecification.R
#
# Supplement of Figure 4 j: signed error per evaluation class (estimate -
# truth, mean of the three standard-Wnt replicates) of every method with
# the three references of the figure, from misspecification_classes.csv of
# scripts/04_07_stats_reference_misspecification.R. A class absent from the
# reference is a square (its estimate is 0, so its error is minus the truth).
# Chart review (roast-my-chart, 2026-12-10): squares instead of open circles,
# which hid that error; empty method columns dropped; the title states the
# finding. Deliberate exception: method names at 45 degrees (#40), since
# 14 methods share each third of the width.
# Output: output/references/pijuan_sala/figures/misspecification_classes.{svg,pdf},
#   PNG copy in docs/images/pijuan_sala/.

root <- here::here()
suppressPackageStartupMessages(library(ggplot2))
source(file.path(root, "R", "02_00_utils.R"))

shared_dir <- file.path(root, "output", "references", "pijuan_sala")
cl <- utils::read.csv(file.path(shared_dir, "misspecification_classes.csv"),
  stringsAsFactors = FALSE, fileEncoding = "UTF-8")
refs <- c(suppinger = "Suppinger (matched)", ps2024_knowledge_wg = "ps2024, knowledge classes",
  ps2024_spillover_wg = "ps2024, all classes")
cl <- cl[cl$reference %in% names(refs), , drop = FALSE]
cl$reference <- factor(refs[cl$reference], levels = refs)
m <- stats::aggregate(cbind(error, truth) ~ method + reference + time + class + estimable, cl, mean)
m$method <- sub(" \\((pseudo-individuals|K \\+ 1|rank 12)\\)", "", sub(" wNNLS", "", m$method))
order_m <- names(sort(tapply(abs(m$error), m$method, mean)))
m$method <- factor(m$method, levels = order_m)
lim <- max(abs(m$error))
m$time <- sub("h$", " h", m$time)
class_order <- unique(m$class[order(m$class %in% c("Pluripotency (merged)", "Other classes"), m$class)])
m$class <- factor(m$class, levels = rev(class_order))

p <- ggplot(m, aes(method, class)) +
  geom_point(aes(fill = error, shape = estimable), size = 3, colour = "grey30", stroke = 0.3) +
  scale_shape_manual(values = c(`TRUE` = 21, `FALSE` = 22), labels = c(`TRUE` = "estimable",
    `FALSE` = "not in the reference"), name = NULL) +
  guides(shape = guide_legend(override.aes = list(fill = "grey80"))) +
  colorspace::scale_fill_continuous_diverging("Blue-Red 3", limits = c(-lim, lim),
    name = "estimate −\ntruth") +
  facet_grid(time ~ reference, scales = "free", space = "free") +
  labs(
    x = NULL, y = NULL,
    title = "Atlas references move mass from the gastruloid types to classes the gastruloids lack",
    subtitle = "Signed error per evaluation class, mean of the three standard-Wnt replicates; methods ordered by mean absolute error; \"Other classes\" have truth 0"
  ) +
  theme_slide() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major = element_line(linewidth = 0.2))
save_figure(p, "misspecification_classes", file.path(shared_dir, "figures"),
  png_dir = file.path("docs", "images", "pijuan_sala"), data = list(classes = m),
  width = 13, height = 7.5)
print(sessionInfo())
