# Plot the two matrices produced by the homepage example in the installed version.
draw_cover <- function(before, after, group, dest) {
  stopifnot(identical(dim(before), c(12L, 2L)), identical(dim(before), dim(after)),
            all(table(group) == 6L), all(is.finite(c(before, after))))
  navy <- "#122b46"
  muted <- "#48607a"
  label <- function(x, y, text, size = 17, anchor = "middle",
                    color = muted, weight = 400) {
    sprintf(paste0('<text x="%.2f" y="%.2f" text-anchor="%s" font-size="%d" ',
                   'font-weight="%d" fill="%s">%s</text>'),
            x, y, anchor, size, weight, color, text)
  }
  marker <- function(x, y, g) {
    ifelse(g == "A",
      sprintf('<circle cx="%.2f" cy="%.2f" r="7" fill="#2056c9" stroke="white" stroke-width="1.5"/>', x, y),
      sprintf('<path d="M%.2f %.2f l8 8 -8 8 -8 -8 Z" fill="white" stroke="#bc490c" stroke-width="3"/>', x, y - 8))
  }
  panel <- function(offset, title, name, values, xticks, yticks) {
    scale <- function(x, ticks) (x - min(ticks)) / diff(range(ticks))
    px <- function(x) 78 + 356 * scale(x, xticks)
    py <- function(y) 312 - 192 * scale(y, yticks)
    stopifnot(all(px(values[, 1]) >= 78 & px(values[, 1]) <= 434),
              all(py(values[, 2]) >= 120 & py(values[, 2]) <= 312))
    c(sprintf('<g transform="translate(%d 0)">', offset),
      '<rect y="62" width="466" height="313" rx="11" fill="#fff" stroke="#d5e2ef"/>',
      label(20, 97, title, 22, "start", navy, 700),
      sprintf('<path d="M%.2f 120 V312" stroke="#dfe9f3"/>', px(xticks)),
      sprintf('<path d="M78 %.2f H434" stroke="#dfe9f3"/>', py(yticks)),
      label(px(xticks), 335, sprintf("%.1f", xticks)),
      label(68, py(yticks) + 6, sprintf("%.1f", yticks), anchor = "end"),
      label(256, 361, paste(name, "1 log variance"), 18),
      '<g transform="translate(21 216) rotate(-90)">',
      label(0, 0, paste(name, "2 log variance"), 18), '</g>',
      marker(px(values[, 1]), py(values[, 2]), group), '</g>')
  }
  writeLines(c(
    '<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="396" viewBox="0 0 1000 396" role="img" aria-labelledby="title desc">',
    '<title id="title">Common spatial patterns on simulated trials</title>',
    '<desc id="desc">The two groups overlap in channel log variance and separate in CSP log variance. The axes differ between panels.</desc>',
    '<rect width="1000" height="396" rx="16" fill="#f4f8fc"/>',
    '<g font-family="Arial, Helvetica, sans-serif">',
    label(26, 39, "CSP", 26, "start", navy, 700),
    label(103, 38, "12 simulated trials held out for testing", 20, "start"),
    marker(737, 31, "A"), label(754, 38, "Class A", 19, "start", "#2056c9", 700),
    marker(868, 31, "B"), label(885, 38, "Class B", 19, "start", "#bc490c", 700),
    panel(22, "Before projection", "Channel", before, (0:6)/10, (0:3)/5),
    panel(512, "After CSP projection", "CSP", after, (-13:-9)*0.4, (-15:-11)*0.4),
    '</g></svg>'), dest)
}
