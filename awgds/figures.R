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
edge_names <- c(wgd = "WGD candidate", candidate = "ADI candidate")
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
  info <- inputs("tree_info")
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
  node_text <- ifelse(nzchar(tree$age), paste(tree$label, tree$age, sep = "   /   "), tree$label)

  if (info$axis != "scale") {
    height <- max(3.15, 1.72 + 0.24 * length(tips))
    width <- max(8.7, 6.9 + 0.060 * max(nchar(tree$tip)))
    x <- y <- numeric(n)
    for (i in branches) x[i] <- x[parent[i]] + edges[i]
    y[tips] <- rev(seq_along(tips))
    children <- split(branches, parent[branches])
    for (i in rev(which(!nzchar(tree$tip)))) y[i] <- mean(range(y[children[[as.character(i)]]]))
    span <- as.numeric(info$span)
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
      ages <- info$axis == "age"
      tx <- to_x(if (ages) span - ticks else ticks)
      line(x_start, 0.69, x_end, 0.69, palette[["edge"]], 0.8)
      line(tx, 0.69, tx, 0.62, palette[["edge"]], 0.8)
      label(tx, 0.49, format(ticks, trim = TRUE, scientific = FALSE), 8, palette[["muted"]], "center")
      label((x_start + x_end) / 2, 0.25,
            if (ages) "Age (Ma)" else "Distance from display root (Myr)",
            9, palette[["muted"]], "center")
      popViewport()
    }
  } else {
    # Equal-angle layout. Each descendant tip occupies the same angular sector.
    height <- max(6.8, 4.8 + 0.11 * length(tips))
    width <- max(9.4, height + 1.5, 6.5 + 0.125 * max(nchar(tree$tip)))
    first <- last <- numeric(n)
    first[tips] <- last[tips] <- seq_along(tips)
    for (i in rev(branches)) {
      p <- parent[i]
      first[p] <- if (first[p] == 0) first[i] else min(first[p], first[i])
      last[p] <- max(last[p], last[i])
    }
    angle <- 2 * pi * ((first + last) / 2 - 0.43) / length(tips)
    x <- y <- numeric(n)
    for (i in branches) {
      x[i] <- x[parent[i]] + edges[i] * cos(angle[i])
      y[i] <- y[parent[i]] + edges[i] * sin(angle[i])
    }
    x_margin <- max(1.52, 0.23 + 0.063 * max(nchar(tree$tip)))
    vertical_room <- height - 1.94
    scale <- min((width - 2 * x_margin) / diff(range(x)), vertical_room / diff(range(y)))
    x <- (x - mean(range(x))) * scale + width / 2
    y <- (y - mean(range(y))) * scale + 0.84 + vertical_room / 2
    display <- gsub("_", " ", tree$tip[tips], fixed = TRUE)
    right <- cos(angle[tips]) >= 0
    tx <- x[tips] + ifelse(right, 0.07, -0.07)
    ty <- y[tips]
    # Separate labels that come together where several terminal branches are short.
    for (side in c(FALSE, TRUE)) {
      ids <- which(right == side)
      ids <- ids[order(ty[ids])]
      for (j in seq_along(ids)[-1]) ty[ids[j]] <- max(ty[ids[j]], ty[ids[j - 1]] + 0.16)
      if (length(ids)) ty[ids] <- ty[ids] - max(0, tail(ty[ids], 1) - (height - 0.64))
    }
    scale_ticks <- pretty(c(0, as.numeric(info$span) / 3), n = 4)
    scale_ticks <- scale_ticks[scale_ticks > 0 & scale_ticks * scale <= width * 0.18]
    scale_length <- if (length(scale_ticks)) max(scale_ticks) else as.numeric(info$span) / 10
    draw <- function() {
      canvas(width, height)
      show_legend(height - 0.26)
      for (i in branches) line(x[parent[i]], y[parent[i]], x[i], y[i], color[i], weight[i])
      for (j in seq_along(tips)) {
        if (abs(y[tips[j]] - ty[j]) > 0.01) {
          line(x[tips[j]], y[tips[j]], tx[j], ty[j], palette[["rule"]], 0.6)
        }
        label(tx[j], ty[j], display[j], 8.8, align = if (right[j]) "left" else "right", face = "italic")
      }
      for (i in marked) {
        mx <- mean(x[c(parent[i], i)])
        my <- mean(y[c(parent[i], i)])
        label(mx, my + 0.12, node_text[i], 8.1, color[i], "center")
      }
      x0 <- 0.46
      x1 <- x0 + scale_length * scale
      line(x0, 0.53, x1, 0.53, palette[["edge"]], 0.9)
      line(c(x0, x1), 0.49, c(x0, x1), 0.57, palette[["edge"]], 0.9)
      label((x0 + x1) / 2, 0.34, paste(format(scale_length, digits = 3), "Myr"),
            8, palette[["muted"]], "center")
      popViewport()
    }
  }
  formats("time_tree", width, height, draw)
}

plot_chromosomes <- function(panel) {
  directory <- file.path(folder, panel)
  chrom <- inputs("chromosomes", directory)
  links <- inputs("links", directory)
  node <- sub("^chromosome_correspondence_", "", panel)
  rows <- c(left = 4.78, reference = 2.62, right = 0.46)
  fills <- c(left = palette[["blue"]], reference = palette[["ink"]], right = palette[["red"]])
  height <- 5.55
  slot <- max(0.275, 0.064 + 0.059 * max(nchar(chrom$chromosome)))
  bar_width <- slot - 0.045
  inset <- max(2.25, 0.63 + 0.063 * max(nchar(chrom$genome_label)))
  width <- max(7.6 + 0.09 * nchar(node), inset + 0.56 + slot * max(table(chrom$row)))
  group <- split(chrom, chrom$row)
  positions <- list()
  for (side in c("reference", "left", "right")) {
    ids <- group[[side]]$chromosome
    if (side != "reference") {
      positive <- links[links$side == side & links$level != "0", , drop = FALSE]
      associated <- split(positions$reference[positive$ref], positive$target)
      centers <- vapply(ids, function(id) {
        if (id %in% names(associated)) mean(associated[[id]]) else Inf
      }, numeric(1))
      ids <- ids[order(centers, seq_along(ids))]
    }
    start <- inset + bar_width / 2
    end <- width - 0.38 - bar_width / 2
    positions[[side]] <- setNames(if (length(ids) == 1) mean(c(start, end)) else
                                   seq(start, end, length.out = length(ids)), ids)
  }

  draw <- function() {
    canvas(width, height)
    lv <- unique(links$level)
    legends <- c("2" = "Shared support", "1" = "Other significant link", "0" = "Below threshold")
    keys <- intersect(c("2", "1", "0"), lv)
    legend_y <- height - 0.29
    label(0.40, legend_y, node, 11, face = "bold")
    next_key <- legend_row(0.76 + text_width(node, 11), legend_y, legends[keys],
                          c("2" = palette[["blue"]], "1" = palette[["pale_blue"]], "0" = palette[["edge"]])[keys],
                          ifelse(keys == "0", 2, 1), ifelse(keys == "2", 2.0, 1.1))
    if (any(chrom$significant == "0")) {
      grid.rect(native(next_key + 0.125), native(legend_y), width = native(0.25), height = native(0.1),
                gp = gpar(fill = palette[["grey"]], col = NA))
      label(next_key + 0.32, legend_y, "No significant link", 8.5, palette[["muted"]])
    }
    for (level in c("0", "1", "2")) {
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
        col <- switch(level, "0" = "#C6CFDB", "1" = if (side == "left") palette[["pale_blue"]] else
                        palette[["pale_red"]], "2" = fills[side])
        grid.bezier(native(cx), native(cy), id = rep(seq_len(nrow(pair)), each = 4),
                    gp = gpar(col = col, lwd = c("0" = 0.45, "1" = 1.15, "2" = 2.05)[level],
                              lty = if (level == "0") 2 else 1,
                              alpha = if (level == "0") 0.60 else 0.89))
      }
    }
    for (side in names(rows)) {
      data <- group[[side]]
      cx <- positions[[side]][data$chromosome]
      cy <- rows[side]
      matched <- data$significant == "1"
      grid.rect(native(cx), native(cy), width = native(bar_width), height = native(0.232),
                gp = gpar(fill = ifelse(matched, fills[side], palette[["grey"]]), col = NA))
      label(cx, cy, data$chromosome, 7.9, ifelse(matched, "white", palette[["ink"]]), "center", "bold")
      label(0.40, cy, data$genome_label[1], 10.2, face = "bold")
    }
    popViewport()
  }
  formats(panel, width, height, draw)
}

for (panel in args[-1]) {
  if (panel == "time_tree") plot_tree() else plot_chromosomes(panel)
}
