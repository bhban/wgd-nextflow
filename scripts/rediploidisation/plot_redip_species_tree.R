#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(optparse)
  library(ape)
  library(ggplot2)
  library(ggtree)
  library(readr)
  library(dplyr)
  library(stringr)
  library(tidyr)
  library(purrr)
})

option_list <- list(
  make_option("--species-tree", type = "character", default = NULL,
              help = "Input species tree in Newick format."),
  make_option("--branch-definitions", type = "character", default = NULL,
              help = "Branch definitions TSV. Expected columns: branch_id, species. Header optional."),
  make_option("--annotation", type = "character", default = NULL,
              help = "Optional annotation TSV with tip_label and Scientific_name columns."),
  make_option("--colors", type = "character", default = NULL,
              help = "Optional colours TSV with branch_id and color columns. Header optional. If omitted, a Magma-style palette is used with the oldest/AORe end in dark purple."),
  make_option("--circos-links", type = "character", default = NULL,
              help = paste(
                "Optional metadata-rich links TSV from make_links.py.",
                "Fractional rediploidisation counts are calculated from",
                "compatible_redip_branches, falling back to redip_branch_range",
                "or redip_branch for older files."
              )),
  make_option("--output", type = "character", default = NULL,
              help = "Output plot path. Extension determines device where possible."),
  make_option("--width", type = "double", default = 8,
              help = "Output plot width in inches."),
  make_option("--height", type = "double", default = 6,
              help = "Output plot height in inches."),
  make_option("--dpi", type = "integer", default = 300,
              help = "Output DPI for raster formats."),
  make_option("--circle-size", type = "double", default = 7,
              help = "Branch marker circle size."),
  make_option("--circle-stroke", type = "double", default = 0.5,
              help = "Branch marker circle stroke width."),
  make_option("--branch-number-size", type = "double", default = 4,
              help = "Branch count label size."),
  make_option("--tip-label-size", type = "double", default = 5,
              help = "Tip label text size."),
  make_option("--tip-label-offset", type = "double", default = 1,
              help = "Tip label offset."),
  make_option("--branch-label-x-offset", type = "double", default = 0.2,
              help = "Horizontal offset for branch count labels."),
  make_option("--branch-label-y-offset", type = "double", default = 0.1,
              help = "Vertical offset for branch count labels."),
  make_option("--count-digits", type = "integer", default = 1,
              help = "Decimal places shown for fractional rediploidisation counts."),
  make_option("--prune-to-branch-species", type = "logical", default = TRUE,
              help = "Prune tree to species present in the branch definitions file.")
)

opt <- parse_args(OptionParser(option_list = option_list))

required <- c("species-tree", "branch-definitions", "output")
missing <- required[vapply(required, function(x) is.null(opt[[x]]) || opt[[x]] == "", logical(1))]

if (length(missing) > 0) {
  stop("Missing required option(s): --", paste(missing, collapse = " --"))
}

branch_sort_key <- function(x) {
  x <- as.character(x)
  ifelse(grepl("^[0-9]+$", x), sprintf("%010d", as.integer(x)), x)
}

circos_color_to_hex <- function(x) {
  x <- str_trim(x)

  if (grepl("^#[0-9A-Fa-f]{6}$", x)) {
    return(toupper(x))
  }

  if (!grepl("^color=[0-9]+,[0-9]+,[0-9]+$", x)) {
    stop(
      "Colour value is not recognised: '", x, "'. ",
      "Use '#RRGGBB' or 'color=R,G,B'."
    )
  }

  rgb_values <- sub("^color=", "", x)
  rgb_values <- as.integer(strsplit(rgb_values, ",", fixed = TRUE)[[1]])

  if (
    length(rgb_values) != 3 ||
    any(is.na(rgb_values)) ||
    any(rgb_values < 0) ||
    any(rgb_values > 255)
  ) {
    stop("Invalid RGB colour value: '", x, "'.")
  }

  rgb(rgb_values[1], rgb_values[2], rgb_values[3], maxColorValue = 255)
}

load_colors <- function(path = NULL, branch_ids) {
  full_palette <- c(
    "color=252,253,191",
    "color=254,221,132",
    "color=254,180,123",
    "color=246,137,120",
    "color=225,100,112",
    "color=192,70,120",
    "color=150,46,126",
    "color=106,31,129",
    "color=63,15,112",
    "color=28,16,68"
  )

  branch_ids <- as.character(branch_ids)
  sorted_branch_ids <- branch_ids[order(branch_sort_key(branch_ids))]

  if (is.null(path) || path == "") {
    n_branches <- length(sorted_branch_ids)
    n_colors <- length(full_palette)

    anchors <- t(vapply(full_palette, function(x) {
      as.numeric(strsplit(sub("^color=", "", x), ",")[[1]])
    }, numeric(3)))
    positions <- seq(0, n_colors - 1, length.out = n_branches)
    channels <- vapply(seq_len(3), function(j) {
      round(approx(seq(0, n_colors - 1), anchors[, j], xout = positions)$y)
    }, numeric(n_branches))
    channels <- matrix(channels, nrow = n_branches, ncol = 3)
    out <- rgb(channels[, 1], channels[, 2], channels[, 3], maxColorValue = 255)
    names(out) <- sorted_branch_ids

    return(out)
  }

  color_tbl <- read_tsv(
    path,
    col_names = FALSE,
    comment = "#",
    show_col_types = FALSE,
    trim_ws = TRUE
  )

  if (ncol(color_tbl) < 2) {
    stop("Colors file must contain at least two columns: branch_id and color.")
  }

  color_tbl <- color_tbl[, 1:2]
  names(color_tbl) <- c("branch_id", "color")

  first_row <- as.character(color_tbl[1, ])

  if (
    tolower(first_row[1]) %in% c("branch_id", "branch", "id") &&
    tolower(first_row[2]) %in% c("color", "colour")
  ) {
    color_tbl <- color_tbl[-1, , drop = FALSE]
  }

  color_tbl <- color_tbl %>%
    mutate(
      branch_id = as.character(branch_id),
      color = as.character(color)
    ) %>%
    filter(
      !is.na(branch_id), branch_id != "",
      !is.na(color), color != ""
    )

  color_dict <- setNames(
    vapply(color_tbl$color, circos_color_to_hex, character(1)),
    color_tbl$branch_id
  )

  missing_colors <- setdiff(branch_ids, names(color_dict))

  if (length(missing_colors) > 0) {
    missing_colors <- missing_colors[order(branch_sort_key(missing_colors))]
    stop(
      "Colors file does not define colors for these branch IDs: ",
      paste(missing_colors, collapse = ", ")
    )
  }

  color_dict[branch_ids]
}

read_branch_definitions <- function(path) {
  raw <- read_tsv(
    path,
    col_names = FALSE,
    comment = "#",
    show_col_types = FALSE,
    trim_ws = TRUE
  )

  if (ncol(raw) < 2) {
    stop("Branch definitions file must contain at least two columns: branch_id and species.")
  }

  raw <- raw[, 1:2]
  names(raw) <- c("branch_id", "species")

  first_row <- as.character(raw[1, ])

  if (
    tolower(first_row[1]) %in% c("branch_id", "branch", "id") &&
    tolower(first_row[2]) %in% c("species", "species_id", "genome_id", "taxon")
  ) {
    raw <- raw[-1, , drop = FALSE]
  }

  raw %>%
    mutate(
      branch_id = as.character(branch_id),
      species = str_trim(as.character(species))
    ) %>%
    filter(
      !is.na(branch_id), branch_id != "",
      !is.na(species), species != ""
    )
}

read_tip_annotation <- function(path) {
  if (is.null(path) || path == "") {
    return(NULL)
  }

  annot <- read_tsv(path, show_col_types = FALSE, trim_ws = TRUE)

  if (!all(c("tip_label", "Scientific_name") %in% names(annot))) {
    stop("Annotation file must contain columns named 'tip_label' and 'Scientific_name'.")
  }

  annot %>%
    mutate(
      tip_label = str_trim(as.character(tip_label)),
      Scientific_name = str_trim(as.character(Scientific_name))
    ) %>%
    filter(
      !is.na(tip_label), tip_label != "",
      !is.na(Scientific_name), Scientific_name != ""
    )
}

expand_branch_range <- function(range_value, valid_branch_ids) {
  range_value <- str_trim(as.character(range_value))

  if (is.na(range_value) || range_value == "") {
    return(character(0))
  }

  if (!str_detect(range_value, "-")) {
    return(range_value)
  }

  parts <- str_split(range_value, "-", n = 2, simplify = TRUE)
  start_id <- str_trim(parts[1])
  end_id <- str_trim(parts[2])

  sorted_valid <- valid_branch_ids[order(branch_sort_key(valid_branch_ids))]

  start_index <- match(start_id, sorted_valid)
  end_index <- match(end_id, sorted_valid)

  if (is.na(start_index) || is.na(end_index)) {
    stop(
      "Could not expand redip_branch_range '", range_value,
      "' because one or both endpoints are absent from branch definitions."
    )
  }

  if (start_index <= end_index) {
    sorted_valid[seq(start_index, end_index)]
  } else {
    sorted_valid[seq(start_index, end_index, by = -1)]
  }
}

extract_compatible_branches <- function(row, valid_branch_ids) {
  if (
    "compatible_redip_branches" %in% names(row) &&
    !is.na(row$compatible_redip_branches) &&
    str_trim(row$compatible_redip_branches) != ""
  ) {
    branches <- str_split(row$compatible_redip_branches, ",")[[1]]
    branches <- str_trim(branches)
    return(branches[branches != ""])
  }

  if (
    "redip_branch_range" %in% names(row) &&
    !is.na(row$redip_branch_range) &&
    str_trim(row$redip_branch_range) != ""
  ) {
    return(expand_branch_range(row$redip_branch_range, valid_branch_ids))
  }

  if (
    "redip_branch" %in% names(row) &&
    !is.na(row$redip_branch) &&
    str_trim(row$redip_branch) != ""
  ) {
    return(str_trim(row$redip_branch))
  }

  character(0)
}

read_fractional_redip_counts <- function(path = NULL, valid_branch_ids) {
  if (is.null(path) || path == "") {
    return(NULL)
  }

  if (!file.exists(path)) {
    stop("Links file does not exist: ", path)
  }

  x <- read_tsv(
    path,
    show_col_types = FALSE,
    trim_ws = TRUE,
    col_types = cols(.default = col_character())
  )

  if (!("redip_branch" %in% names(x))) {
    stop("Links file must contain a 'redip_branch' column: ", path)
  }

  has_range_metadata <- any(
    c("compatible_redip_branches", "redip_branch_range") %in% names(x)
  )

  if (!has_range_metadata) {
    warning(
      "Links file does not contain compatible_redip_branches or ",
      "redip_branch_range. Falling back to exact redip_branch counts."
    )
  }

  if (nrow(x) == 0) {
    return(tibble(branch_id = character(), duplication_count = double()))
  }

  contributions <- map_dfr(
    seq_len(nrow(x)),
    function(i) {
      row <- x[i, , drop = FALSE]
      branches <- unique(extract_compatible_branches(row, valid_branch_ids))

      if (length(branches) == 0) {
        return(tibble(branch_id = character(), contribution = double()))
      }

      unknown <- setdiff(branches, valid_branch_ids)

      if (length(unknown) > 0) {
        stop(
          "Links row ", i,
          " contains branch ID(s) absent from branch definitions: ",
          paste(unknown, collapse = ", ")
        )
      }

      tibble(
        branch_id = branches,
        contribution = rep(1 / length(branches), length(branches))
      )
    }
  )

  contributions %>%
    group_by(branch_id) %>%
    summarise(
      duplication_count = sum(contribution),
      .groups = "drop"
    )
}

format_redip_count <- function(x, digits = 1) {
  if (is.na(x)) {
    return(NA_character_)
  }

  rounded <- round(x, digits)

  if (abs(rounded - round(rounded)) < 10^(-(digits + 2))) {
    return(as.character(as.integer(round(rounded))))
  }

  format(rounded, nsmall = digits, trim = TRUE, scientific = FALSE)
}

get_branch_node <- function(tree, species_vec) {
  species_vec <- unique(species_vec)

  if (length(species_vec) == 1) {
    tip_index <- which(tree$tip.label == species_vec)

    if (length(tip_index) != 1) {
      stop("Could not uniquely match tip: ", species_vec)
    }

    return(tip_index)
  }

  node <- getMRCA(tree, species_vec)

  if (is.null(node)) {
    stop(
      "Could not find MRCA for species set: ",
      paste(species_vec, collapse = ", ")
    )
  }

  node
}

tr <- read.tree(opt$`species-tree`)
branch_defs <- read_branch_definitions(opt$`branch-definitions`)
allowed_species <- unique(branch_defs$species)

missing_species <- setdiff(allowed_species, tr$tip.label)

if (length(missing_species) > 0) {
  stop(
    "These species from the branch-definition file were not found in the tree: ",
    paste(missing_species, collapse = ", ")
  )
}

if (isTRUE(opt$`prune-to-branch-species`)) {
  tr_plot <- keep.tip(tr, allowed_species)
} else {
  tr_plot <- tr
}

annot <- read_tip_annotation(opt$annotation)

if (is.null(annot)) {
  tip_map <- setNames(tr_plot$tip.label, tr_plot$tip.label)
} else {
  tip_map <- setNames(annot$Scientific_name, annot$tip_label)
}

branch_ids <- unique(as.character(branch_defs$branch_id))
branch_ids <- branch_ids[order(branch_sort_key(branch_ids))]

branch_colors <- load_colors(opt$colors, branch_ids)

fractional_branch_counts <- read_fractional_redip_counts(
  path = opt$`circos-links`,
  valid_branch_ids = branch_ids
)

branch_nodes <- branch_defs %>%
  group_by(branch_id) %>%
  summarise(species = list(unique(species)), .groups = "drop") %>%
  rowwise() %>%
  mutate(
    node = get_branch_node(tr_plot, unlist(species)),
    color = unname(branch_colors[as.character(branch_id)])
  ) %>%
  ungroup()

if (!is.null(fractional_branch_counts)) {
  branch_nodes <- branch_nodes %>%
    left_join(fractional_branch_counts, by = "branch_id") %>%
    mutate(duplication_count = replace_na(duplication_count, 0))
} else {
  branch_nodes <- branch_nodes %>%
    mutate(duplication_count = NA_real_)
}

branch_nodes <- branch_nodes %>%
  arrange(branch_sort_key(branch_id))

p_base <- suppressWarnings(ggtree(tr_plot, size = 0.8))

tree_df <- p_base$data %>%
  mutate(label = if_else(is.na(label), "", label)) %>%
  mutate(
    display_label = if_else(
      isTip & label %in% names(tip_map),
      unname(tip_map[label]),
      label
    )
  )

circle_df <- tree_df %>%
  select(node, x, y, label, isTip) %>%
  inner_join(
    branch_nodes %>% select(branch_id, node, color, duplication_count),
    by = "node"
  ) %>%
  mutate(
    label_x = x + opt$`branch-label-x-offset`,
    label_y = y + opt$`branch-label-y-offset`,
    node_label = if_else(
      is.na(duplication_count),
      as.character(branch_id),
      vapply(
        duplication_count,
        format_redip_count,
        character(1),
        digits = opt$`count-digits`
      )
    )
  )

p_redip <- suppressWarnings(
  ggtree(tr_plot, size = 0.8) %<+% tree_df +
    geom_tiplab(
      aes(label = display_label),
      align = TRUE,
      linesize = 0,
      size = opt$`tip-label-size`,
      fontface = 3,
      offset = opt$`tip-label-offset`
    ) +
    geom_point(
      data = circle_df,
      aes(x = x, y = y, fill = color),
      shape = 21,
      size = opt$`circle-size`,
      color = "black",
      stroke = opt$`circle-stroke`
    ) +
    geom_text(
      data = circle_df,
      aes(x = label_x, y = label_y, label = node_label),
      size = opt$`branch-number-size`,
      hjust = 0.5,
      vjust = 0,
      fontface = "bold"
    ) +
    scale_fill_identity() +
    theme_tree2() +
    theme(
      legend.position = "none",
      plot.margin = margin(20, 80, 20, 20)
    ) +
    xlim(0, 15) +
    theme_tree()
)

ggsave(
  filename = opt$output,
  plot = p_redip,
  width = opt$width,
  height = opt$height,
  dpi = opt$dpi,
  limitsize = FALSE
)

if (!is.null(fractional_branch_counts)) {
  message("Fractional rediploidisation counts:")
  for (i in seq_len(nrow(fractional_branch_counts))) {
    message(
      "  branch ",
      fractional_branch_counts$branch_id[i],
      ": ",
      format_redip_count(
        fractional_branch_counts$duplication_count[i],
        digits = opt$`count-digits`
      )
    )
  }
}

message("Wrote redip species tree plot: ", opt$output)
