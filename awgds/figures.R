# AWGDS vector figures. The CLI normalizes saved analysis tables before drawing.
args <- commandArgs(trailingOnly = TRUE)
if (!requireNamespace("svglite", quietly = TRUE)) {
  stop("Install the R package svglite in the Rscript environment before running awgds plot.", call. = FALSE)
}
library(grid)

folder <- args[1]
inputs <- function(name, directory = folder) {
  read.delim(file.path(directory, paste0(name, ".tsv")), colClasses = "character",
             na.strings = NULL, check.names = FALSE, fileEncoding = "UTF-8")
}

palette <- c(ink = "#23354C", muted = "#4F6174", rule = "#CDD7E1", edge = "#7B8795",
             red = "#B6384D", blue = "#285F9F", grey = "#DDE4EB",
             pale_blue = "#91B2D3", pale_red = "#D996A1")
edge_colors <- c(wgd = palette[["red"]], candidate = palette[["blue"]])
edge_names <- c(wgd = "Candidate WGD", candidate = "Above ADI threshold")
native <- function(x) unit(x, "native")
label <- function(x, y, value, size = 9, color = palette[["ink"]], align = "left", face = "plain") {
  grid.text(value, native(x), native(y), just = align,
            gp = gpar(fontsize = size, col = color, fontface = face))
}
line <- function(x0, y0, x1, y1, color, width = 1, dash = 1) {
  grid.segments(native(x0), native(y0), native(x1), native(y1),
                gp = gpar(col = color, lwd = width, lty = dash, lineend = "round"))
}
text_width <- function(value, size) {
  convertWidth(grobWidth(textGrob(value, gp = gpar(fontsize = size))), "inches", valueOnly = TRUE)
}
canvas <- function(width, height) {
  grid.newpage()
  pushViewport(viewport(xscale = c(0, width), yscale = c(0, height)))
}
legend_row <- function(x, y, values, colors, dashes, widths) {
  for (i in seq_along(values)) {
    line(x, y, x + 0.25, y, colors[i], widths[i], dashes[i])
    label(x + 0.32, y, values[i], 8.5, palette[["muted"]])
    x <- x + 0.55 + text_width(values[i], 8.5)
  }
  x
}
formats <- function(name, width, height, draw) {
  path <- file.path(folder, name)
  for (format in c("svg", "pdf")) {
    file <- paste0(path, ".", format)
    if (format == "svg") {
      svglite::svglite(file, width = width, height = height, bg = "white", fix_text_size = FALSE)
    } else if (capabilities("cairo")) {
      grDevices::cairo_pdf(file, width = width, height = height, family = "sans", bg = "white")
    } else {
      grDevices::pdf(file, width = width, height = height, useDingbats = FALSE)
    }
    tryCatch(draw(), finally = grDevices::dev.off())
  }
}

plot_tree <- function() {
  tree <- inputs("tree")
  n <- nrow(tree)
  parent <- match(tree$parent, tree$node)
  tips <- which(nzchar(tree$tip))
  branches <- seq.int(2, n)
  edges <- as.numeric(tree$length)
  groups <- names(edge_colors)[names(edge_colors) %in% tree$kind]
  color <- ifelse(nzchar(tree$kind), edge_colors[tree$kind], palette[["edge"]])
  weight <- ifelse(tree$kind == "wgd", 2.6, ifelse(nzchar(tree$kind), 1.8, 0.9))
  show_legend <- function(y) {
    legend_row(0.40, y, edge_names[groups], edge_colors[groups],
               rep(1, length(groups)), ifelse(groups == "wgd", 2.6, 1.8))
  }
  marked <- which(nzchar(tree$label))
  node_text <- tree$label
  height <- max(3.15, 1.72 + 0.24 * length(tips))
  width <- max(8.7, 6.9 + 0.060 * max(nchar(tree$tip)))
  x <- y <- numeric(n)
  for (i in branches) x[i] <- x[parent[i]] + edges[i]
  y[tips] <- rev(seq_along(tips))
  children <- split(branches, parent[branches])
  for (i in rev(which(!nzchar(tree$tip)))) y[i] <- mean(range(y[children[[as.character(i)]]]))
  span <- max(x)
  x_start <- 0.63
  x_end <- width - max(2.02, 0.27 + 0.060 * max(nchar(tree$tip)))
  to_x <- function(t) x_start + (x_end - x_start) * t / span
  x <- to_x(x)
  y <- 1.12 + (height - 1.77) * (y - 1) / (length(tips) - 1)

  draw <- function() {
    canvas(width, height)
    show_legend(height - 0.26)
    for (node in names(children)) {
      i <- as.integer(node)
      ys <- range(y[children[[node]]])
      line(x[i], ys[1], x[i], ys[2], palette[["edge"]], 0.9)
    }
    order <- c(branches[!nzchar(tree$kind[branches])], branches[nzchar(tree$kind[branches])])
    for (i in order) line(x[parent[i]], y[i], x[i], y[i], color[i], weight[i])
    label(x[tips] + 0.07, y[tips], gsub("_", " ", tree$tip[tips], fixed = TRUE), 9.2, face = "italic")
    for (i in marked) {
      center <- (x[i] + x[parent[i]]) / 2
      tw <- text_width(node_text[i], 8.1)
      center <- max(0.38 + tw / 2, min(center, x_end - tw / 2 + 0.05))
      label(center, y[i] + 0.105, node_text[i], 8.1, color[i], "center")
    }
    ticks <- pretty(c(0, span), n = 5)
    ticks <- ticks[ticks >= 0 & ticks <= span]
    tx <- to_x(ticks)
    line(x_start, 0.69, x_end, 0.69, palette[["edge"]], 0.8)
    line(tx, 0.69, tx, 0.62, palette[["edge"]], 0.8)
    label(tx, 0.49, format(ticks, trim = TRUE, scientific = FALSE), 8, palette[["muted"]], "center")
    label((x_start + x_end) / 2, 0.25,
          "Distance from root (OrthoFinder branch units)",
          9, palette[["muted"]], "center")
    popViewport()
  }
  formats("species_tree", width, height, draw)
}

plot_chromosomes <- function(panel) {
  directory <- file.path(folder, panel)
  chrom <- inputs("chromosomes", directory)
  links <- inputs("links", directory)
  node <- sub("^chromosome_correspondence_", "", panel)
  rows <- c(left = 4.78, reference = 2.62, right = 0.46)
  fills <- c("3" = palette[["red"]], "2" = palette[["blue"]],
             "1" = palette[["pale_blue"]], "0" = palette[["grey"]])
  legend_labels <- c("3" = "Independently shared", "2" = "Shared",
                     "1" = "Corresponding", "0" = "No correspondence")
  height <- 5.55
  slot <- max(0.275, 0.064 + 0.059 * max(nchar(chrom$chromosome)))
  # A pattern label belongs only to the selected reference chromosome.
  chrom$display <- ifelse(nzchar(chrom$pattern), paste0(chrom$chromosome, "  [", chrom$pattern, "]"),
                          chrom$chromosome)
  bar_width <- slot - 0.045
  ref_width <- max(bar_width, 0.11 + 0.073 * max(nchar(chrom$display[chrom$row == "reference"])))
  inset <- max(2.25, 0.63 + 0.063 * max(nchar(chrom$genome_label)))
  width <- max(7.6 + 0.09 * nchar(node), inset + 0.56 + slot * max(table(chrom$row)))
  width <- max(width, inset + 0.56 + (ref_width + 0.045) * sum(chrom$row == "reference"))
  group <- split(chrom, chrom$row)
  positions <- list()
  for (side in c("reference", "left", "right")) {
    ids <- group[[side]]$chromosome
    if (side != "reference") {
      positive <- links[links$side == side, , drop = FALSE]
      associated <- split(positions$reference[positive$ref], positive$target)
      centers <- vapply(ids, function(id) {
        if (id %in% names(associated)) mean(associated[[id]]) else Inf
      }, numeric(1))
      ids <- ids[order(centers, seq_along(ids))]
    }
    half <- if (side == "reference") ref_width / 2 else bar_width / 2
    start <- inset + half
    end <- width - 0.38 - half
    positions[[side]] <- setNames(if (length(ids) == 1) mean(c(start, end)) else
                                   seq(start, end, length.out = length(ids)), ids)
  }

  draw <- function() {
    canvas(width, height)
    legend_y <- height - 0.29
    label(0.40, legend_y, node, 11, face = "bold")
    next_key <- 0.76 + text_width(node, 11)
    keys <- if (any(chrom$level == "3")) c("3", "2", "1", "0") else c("2", "1", "0")
    for (i in keys) {
      grid.rect(native(next_key + 0.125), native(legend_y), width = native(0.25), height = native(0.1),
                gp = gpar(fill = fills[i], col = NA))
      label(next_key + 0.32, legend_y, legend_labels[i], 8.5, palette[["muted"]])
      next_key <- next_key + 0.55 + text_width(legend_labels[i], 8.5)
    }
    for (level in c("1", "2", "3")) {
      for (side in c("left", "right")) {
        pair <- links[links$side == side & links$level == level, , drop = FALSE]
        if (!nrow(pair)) next
        x0 <- positions$reference[pair$ref]
        x1 <- positions[[side]][pair$target]
        d <- if (side == "left") 1 else -1
        y0 <- rows["reference"] + d * 0.116
        y1 <- rows[side] - d * 0.116
        adjust <- (y1 - y0) * 0.48
        cx <- as.vector(rbind(x0, x0, x1, x1))
        cy <- rep(c(y0, y0 + adjust, y1 - adjust, y1), times = nrow(pair))
        grid.bezier(native(cx), native(cy), id = rep(seq_len(nrow(pair)), each = 4),
                    gp = gpar(col = fills[level], lwd = c("1" = 1.15, "2" = 2.05, "3" = 2.40)[level],
                              alpha = 0.89))
      }
    }
    for (side in names(rows)) {
      data <- group[[side]]
      cx <- positions[[side]][data$chromosome]
      cy <- rows[side]
      bw <- if (side == "reference") ref_width else bar_width
      grid.rect(native(cx), native(cy), width = native(bw), height = native(0.232),
                gp = gpar(fill = fills[data$level], col = NA))
      label(cx, cy, data$display, 7.9,
            ifelse(data$level %in% c("2", "3"), "white", palette[["ink"]]), "center", "bold")
      label(0.40, cy, data$genome_label[1], 10.2, face = "bold")
    }
    popViewport()
  }
  formats(panel, width, height, draw)
}

for (panel in args[-1]) {
  if (panel == "species_tree") plot_tree() else plot_chromosomes(panel)
}
