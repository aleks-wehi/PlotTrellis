# Figure-building helpers shared by the composer app (R/app-main.R) and the code API
# (R/api-main.R), so a figure made either way gets the same entries, settings and
# colours. The genome, track items and OrgDb are arguments, not globals.

PALETTE <- c("#1f78b4","#33a02c","#e31a1c","#ff7f00","#6a3d9a",
             "#a6761d","#e6ab02","#66a61e","#e7298a","#7570b3")

# Treat NULL/NA/non-finite/list alike as "unset" (list: a settings file written
# without toJSON(null = "null"), as .pt_write_project_files() now writes it,
# stores a NULL setting as {}, which fromJSON() reads back as an empty list);
# shared by RENDER_CFG's hic_height and hic_resolution, both falling back to
# auto.
clean_optional_numeric <- function(v) {
  if (is.null(v) || is.list(v) || is.na(v) || !is.finite(v)) NULL else v
}

# Every render/lookup call site's single "cfg" object. Bundles a few
# genome-derived fields (orgdb_pkg/genome_label/tx_*_lookup_path) alongside the
# flat CFG keys purely so callers keep getting one object with both, plus the
# project's cache folder.
.pt_render_cfg <- function(CFG, GENOME, cache_dir) list(
  txdb_path   = GENOME$txdb_path,
  cache_dir   = cache_dir,
  gtf_path    = CFG$gtf_path,
  samples     = CFG$samples,
  orgdb_pkg           = GENOME$orgdb,
  genome_label        = GENOME$genome_label,
  tx_name_lookup_path = GENOME$tx_name_lookup_path,
  tx_meta_lookup_path = GENOME$tx_meta_lookup_path,
  data_dir    = CFG$data_dir,
  font        = trimws(CFG$font %||% "DejaVu Sans"),
  fontsize    = CFG$fontsize %||% 8L,
  page_w      = CFG$page_w %||% 9,
  chr_fmt     = CFG$chr_fmt %||% "dot",
  show_track_axes = CFG$show_track_axes %||% TRUE,
  show_title      = CFG$show_title %||% TRUE,
  show_scale_bar  = CFG$show_scale_bar %||% TRUE,
  hic_norm    = (function(n) if (nzchar(n)) n else "KR")(
    trimws(CFG$hic_norm %||% "")
  ),
  hic_style   = CFG$hic_style %||% "rectangle",
  hic_colour_scale = CFG$hic_colour_scale %||% "linear",
  zrange_cap  = .pt_hic_zrange_cap(CFG$zrange_cap, bad = NULL),
  atac_height  = CFG$atac_height %||% 0.85,
  hic_height   = clean_optional_numeric(CFG$hic_height),
  hic_res_mode = CFG$hic_res_mode %||% "auto",
  hic_max_bins_per_view = CFG$hic_max_bins_per_view %||% 500,
  hic_resolution = clean_optional_numeric(CFG$hic_resolution),
  diff_colour_lo  = trimws(CFG$diff_colour_lo %||% "#0033CC"),
  diff_colour_hi  = trimws(CFG$diff_colour_hi %||% "#CC0000"),
  junction_opacity_cap = CFG$junction_opacity_cap %||% 2,
  min_junction_support = CFG$min_junction_support %||% 0,
  min_display_tpm = CFG$min_display_tpm %||% 1,
  reference_colour  = trimws(CFG$reference_colour %||% "#4D4D4D"),
  comparison_colour = trimws(CFG$comparison_colour %||% "#56B4E9"),
  gene_flank_pct  = CFG$gene_flank_pct %||% 15,
  uniprot_reviewed_only = CFG$uniprot_reviewed_only %||% FALSE,
  arc_clip_partial = CFG$arc_clip_partial %||% FALSE,
  junction_height  = CFG$junction_height %||% 0.85,
  diff_shared_alpha = CFG$diff_shared_alpha %||% 0.15
)

# The project's render settings `cfg` with pt_figure()'s `settings` laid over
# them. Anything that would be ignored or drawn as something else (an unknown
# name, an unusable value) stops: a figure must not differ silently from what
# its code says.
.pt_figure_cfg <- function(cfg, settings) {
  if (is.null(settings)) return(cfg)
  fail <- function(...) stop("settings: ", ..., call. = FALSE)
  nms <- names(settings) %||% rep("", length(settings))
  if (!is.list(settings) || !all(nzchar(nms)))
    fail("give a named list, such as list(fontsize = 10).")
  if (anyDuplicated(nms))
    fail("'", nms[anyDuplicated(nms)], "' is given twice.")
  defaults <- .pt_display_defaults()
  unknown <- setdiff(nms, names(defaults))
  if (length(unknown))
    fail("no setting called ", paste0("'", unknown, "'", collapse = ", "),
         ". See vignette(\"settings\", package = \"PlotTrellis\").")
  if ("uniprot_reviewed_only" %in% nms)
    fail("'uniprot_reviewed_only' changes the app's Gene info panel, not ",
         "figures.")
  for (k in nms) {
    v <- settings[[k]]
    if (is.null(v)) {
      cfg[k] <- defaults[k]
      next
    }
    needs <- .pt_setting_needs(k, v, defaults[[k]])
    if (!is.null(needs)) fail("'", k, "' must be ", needs, ".")
    cfg[k] <- list(if (k == "zrange_cap") .pt_hic_zrange_cap(v) else v)
  }
  if (!is.null(settings$hic_resolution) &&
      !identical(cfg$hic_res_mode, "fixed"))
    fail("'hic_resolution' is only used with hic_res_mode = \"fixed\".")
  cfg
}

# What display setting `k` must be, when `v` is not that; NULL when `v` is fine.
# `default` is the setting's default, NULL for the ones that are automatic.
.pt_setting_needs <- function(k, v, default) {
  one <- length(v) == 1 && !is.list(v) && !is.na(v)
  choices <- list(chr_fmt = c("dot", "space", "plain"),
                  hic_style = c("rectangle", "triangle"),
                  hic_colour_scale = c("linear", "log"),
                  hic_res_mode = c("auto", "finest", "fixed"))[[k]]
  if (!is.null(choices))
    return(if (!(one && v %in% choices))
      paste0("one of ", paste0("\"", choices, "\"", collapse = ", ")))
  if (k == "zrange_cap") {
    cap <- if (one) .pt_hic_zrange_cap(v, bad = 0) else 0
    return(if (is.numeric(cap) && cap <= 0)
      "\"max\", \"p95\", \"p90\" or a number above 0")
  }
  if (is.logical(default))
    return(if (!(one && is.logical(v))) "TRUE or FALSE")
  if (grepl("colour", k))
    return(if (!(one && is.character(v) &&
                 !inherits(try(grDevices::col2rgb(v), silent = TRUE),
                           "try-error")))
      "a colour, such as \"#CC0000\"")
  if (is.character(default))
    return(if (!(one && is.character(v) && nzchar(trimws(v)))) "a name")
  number <- one && is.numeric(v) && is.finite(v)
  if (k == "fontsize")
    return(if (!(number && v >= 1 && v == round(v))) "a whole number above 0")
  if (k == "diff_shared_alpha")
    return(if (!(number && v >= 0 && v <= 1)) "a number from 0 to 1")
  if (k %in% c("gene_flank_pct", "min_junction_support", "min_display_tpm"))
    return(if (!(number && v >= 0)) "a number, 0 or above")
  if (!(number && v > 0)) "a number above 0"
}

# render_all()'s settings, from a .pt_render_cfg() object (the app adds
# title/output_path per render).
.pt_settings_base <- function(cfg) list(
  page_w    = cfg$page_w,
  font      = cfg$font,
  fontsize  = as.integer(cfg$fontsize),
  hic_norm  = cfg$hic_norm,
  zrange_cap = cfg$zrange_cap,
  hic_style = cfg$hic_style,
  hic_colour_scale = cfg$hic_colour_scale,
  hic_res_mode = cfg$hic_res_mode,
  hic_height   = cfg$hic_height,
  hic_max_bins_per_view = cfg$hic_max_bins_per_view,
  hic_resolution = cfg$hic_resolution,
  atac_height = cfg$atac_height,
  chr_fmt   = cfg$chr_fmt,
  show_track_axes = cfg$show_track_axes,
  show_title      = cfg$show_title,
  show_scale_bar  = cfg$show_scale_bar,
  txdb_path = cfg$txdb_path,
  cache_dir = cfg$cache_dir,
  gtf_path  = cfg$gtf_path,
  orgdb_pkg           = cfg$orgdb_pkg,
  genome_label        = cfg$genome_label,
  tx_name_lookup_path = cfg$tx_name_lookup_path,
  tx_meta_lookup_path = cfg$tx_meta_lookup_path,
  data_dir = cfg$data_dir,
  samples  = cfg$samples,
  diff_colour_lo  = cfg$diff_colour_lo,
  diff_colour_hi  = cfg$diff_colour_hi,
  junction_opacity_cap = cfg$junction_opacity_cap,
  min_junction_support = cfg$min_junction_support,
  min_display_tpm = cfg$min_display_tpm,
  reference_colour  = cfg$reference_colour,
  comparison_colour = cfg$comparison_colour,
  arc_clip_partial  = cfg$arc_clip_partial,
  junction_height   = cfg$junction_height,
  diff_shared_alpha = cfg$diff_shared_alpha
)

# Why a region can't be drawn (its end not after its start, or a missing
# coordinate), or NULL when it can. Shared by pt_figure(), the gene lookup and
# render_all().
.pt_region_error <- function(start, end) {
  start <- suppressWarnings(as.numeric(start))
  end <- suppressWarnings(as.numeric(end))
  if (length(start) != 1 || length(end) != 1 || !is.finite(start) ||
      !is.finite(end))
    return("The region needs a start and an end position.")
  if (max(start, end) > .Machine$integer.max)
    return(sprintf("The region's positions must be below %s.",
                   format(.Machine$integer.max, big.mark = ",")))
  if (end <= start)
    return(sprintf("The region's end (%s) must be after its start (%s).",
                   format(end, big.mark = ",", scientific = FALSE),
                   format(start, big.mark = ",", scientific = FALSE)))
  NULL
}

# Gene query (symbol in any case, or Ensembl gene ID; see resolve_gene_query())
# -> coords, the canonical symbol every track/panel keys on, and a user-facing
# error.
.pt_resolve_gene_region <- function(query, txdb, flank_pct, orgdb_pkg,
                                    all_genes, genome_label) {
  gene_names <- .pt_gene_names(txdb)
  q <- resolve_gene_query(query, orgdb_pkg, all_genes, gene_names)
  result <- if (is.na(q$symbol)) NULL else
    gene_to_coords(q$symbol, txdb = txdb, flank_pct = flank_pct,
                   orgdb_pkg = orgdb_pkg, ensembl_id = q$ensembl)
  if (is.null(result))
    list(region = NULL, symbol = NA_character_,
         error = q$error %||% if (!is.na(q$symbol) && !is.null(gene_names))
           # A gene the OrgDb knows that the project's GTF does not have.
           paste0("'", trimws(query), "' is not in this project's GTF (",
                  attr(gene_names, "gtf"), ")")
         else paste0(
           "'", query, "' not found in ", genome_label,
           ": enter a gene symbol (e.g. Pax5) or an Ensembl gene ID"
         ))
  else if (!is.null(.pt_region_error(result$start, result$end)))
    # A flank of about -50% or less cuts the gene away from both sides.
    list(region = NULL, symbol = q$symbol,
         error = sprintf(
           "A gene flank of %s%% leaves nothing of %s to show: use a larger flank.",
           format(flank_pct * 100), q$symbol
         ))
  else
    list(region = result, symbol = q$symbol, error = NULL,
         note = if (length(q$also)) paste0(
           q$ensembl, " is also named ", paste(q$also, collapse = ", ")
         ))
}

# Per-sample colour: the samples.txt colour column when present, else PALETTE in
# sample order.
.pt_sample_colours <- function(samples_df) {
  samples <- unique(vapply(samples_df, function(r) r$display, character(1)))
  setNames(
    vapply(seq_along(samples), function(i) {
      s   <- samples[i]
      row <- Find(function(r) r$display == s, samples_df)
      if (!is.null(row) && !is.na(row$colour %||% NA_character_))
        return(row$colour)
      PALETTE[((i - 1L) %% length(PALETTE)) + 1L]
    }, character(1)),
    samples
  )
}

# Converts track items (picker selections, viz-track-detection.R's shape) into
# render_all()'s entry shape; height/data are always NULL here since
# render_all()'s settings_<viz>() functions compute height themselves.
.pt_build_entries <- function(figure_labels, track_items, col_map, settings) {
  Filter(Negate(is.null), lapply(figure_labels, function(lbl) {
    sp <- track_items[[lbl]]
    if (is.null(sp)) return(NULL)

    # Comparison items carry `samples` = c(reference_display,
    # comparison_display) instead of a single colour_key.
    # control_colour/treatment_colour are resolved HERE, from two fixed
    # per-project ROLE colours (settings$
    # reference_colour/comparison_colour), never from either condition's own
    # identity/PALETTE colour -- "which one is the baseline" reads the same
    # way in every comparison track regardless of the samples involved.
    if (!is.null(sp$samples) && length(sp$samples) == 2) {
      known <- c("key", "label", "type", "name", "sample", "file", "colour_key",
                 "samples", "control_label", "treatment_label", "control_path",
                 "treatment_path")
      # e.g. junctions_mirrored_diff_tpm_scaled's control_quant/treatment_quant
      extra <- sp[setdiff(names(sp), known)]
      return(c(list(
        viz = sp$type, name = sp$name,
        control_label = sp$control_label, treatment_label = sp$treatment_label,
        control_path  = sp$control_path,  treatment_path  = sp$treatment_path,
        control_colour   = settings$reference_colour  %||% "#4D4D4D",
        treatment_colour = settings$comparison_colour %||% "#56B4E9",
        height = NULL, data = NULL
      ), extra))
    }

    col <- if (!is.na(sp$colour_key %||% NA))
      col_map[[sp$colour_key]] else NA_character_
    entry <- list(viz = sp$type, height = NULL, data = NULL)
    if (is.na(sp$sample %||% NA)) return(entry)  # a sample-free track
    # A per-sample track: its sample and colour, then the item's data fields,
    # then the project settings its module copies into each entry. The data
    # fields are the item's name, its path (from the module's path_field) and
    # whatever its own detect_<key>() put on the item, except fields named like
    # the entry's own (viz, height, data, colour, path, the module's entry
    # settings). An item made by the generic detection keeps an NA path, so a
    # track with no file says so; one made by a detect_<key>() has a path only
    # when its path field holds one.
    info <- .pt_viz_info(sp$type)
    ui <- c("key", "label", "type", "sample", "file", "colour_key", "broken",
            info$path_field)
    data <- sp[setdiff(names(sp), c(ui, "viz", "height", "data", "colour",
                                    "path"))]
    path <- sp[[info$path_field]]
    no_path <- length(path) == 0 || (length(path) == 1 && is.na(path))
    if (is.null(.pt_module_fn("detect", sp$type)) || !no_path) data$path <- path
    entry <- c(entry, list(sample = sp$sample, colour = col), data)
    for (s in info$entry_settings) entry[[s]] <- settings[[s]]
    entry
  }))
}
