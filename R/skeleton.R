# 3D skeletons from pose estimates ----
#
# Port of skeleton.py (DISSeCT, Romain Fayat): poses in the format of anipose
# (one row per frame, columns <bodypart>_x, <bodypart>_y, <bodypart>_z),
# drawn with the 3D scenes of imuAnalysis (static base graphics, or
# interactive rgl windows).

#' Skeleton Scheme
#'
#' The bones of the rat skeleton of the example pose data: a matrix with one
#' row per bone and the two body parts it joins, as \code{SCHEME} in the
#' Python implementation.
#'
#' @format A character matrix with 14 rows and 2 columns.
#' @examples
#' SCHEME
#' bodyparts_from_scheme(SCHEME)
#' @export
SCHEME <- matrix(c(
  "snout", "earBaseR",
  "snout", "earBaseL",
  "earBaseR", "earBaseL",
  "earBaseR", "neck",
  "earBaseL", "neck",
  "snout", "neck",
  "neck", "forePawR",
  "neck", "forePawL",
  "neck", "middleSpine",
  "middleSpine", "tailBase",
  "tailBase", "tailMiddle",
  "tailMiddle", "tailTip",
  "tailBase", "hindPawR",
  "tailBase", "hindPawL"
), ncol = 2, byrow = TRUE)

# Antero-posterior color index (from 1) of each bone and body part
.BONE_COLOR_IDX <- c("snout-earBaseR" = 1, "snout-earBaseL" = 1, "earBaseR-earBaseL" = 2,
                     "earBaseR-neck" = 2, "earBaseL-neck" = 2, "snout-neck" = 2,
                     "neck-forePawR" = 3, "neck-forePawL" = 3, "neck-middleSpine" = 4,
                     "middleSpine-tailBase" = 4, "tailBase-tailMiddle" = 5,
                     "tailMiddle-tailTip" = 5, "tailBase-hindPawR" = 6, "tailBase-hindPawL" = 6)
.BODYPART_COLOR_IDX <- c(forePawR = 3, hindPawR = 6, forePawL = 3, earBaseR = 2, tailMiddle = 5,
                         snout = 1, tailBase = 5, earBaseL = 2, middleSpine = 4, hindPawL = 6,
                         tailTip = 5, neck = 4)

#' Body Parts and Coordinates of a Pose
#'
#' \code{bodyparts_from_scheme()} lists the body parts of a skeleton scheme,
#' in order of first appearance. \code{get_points()} returns the coordinates
#' of body parts in one frame, and \code{get_skeleton()} those of the two
#' ends of each bone. As in the Python implementation.
#'
#' @param scheme Matrix with 2 columns (or list of pairs) of body parts, e.g.
#'   \code{SCHEME}.
#' @param pose_frame One frame of a pose: a one-row data frame or a named
#'   vector, with the columns \code{<bodypart>_x}, \code{_y} and \code{_z}.
#' @param bodyparts Body parts.
#'
#' @return \code{bodyparts_from_scheme()}: a character vector.
#'   \code{get_points()}: a matrix with one row per body part and columns
#'   x, y, z. \code{get_skeleton()}: an array (bones x 2 ends x 3).
#'
#' @examples
#' frame <- c(a_x = 0, a_y = 0, a_z = 0, b_x = 1, b_y = 0, b_z = 0)
#' get_skeleton(frame, rbind(c("a", "b")))
#'
#' @export
bodyparts_from_scheme <- function(scheme) {
  unique(as.vector(t(.as_scheme(scheme))))
}

#' @rdname bodyparts_from_scheme
#' @export
get_points <- function(pose_frame, bodyparts) {
  cols <- paste0(rep(bodyparts, each = 3), c("_x", "_y", "_z"))
  available <- if (is.null(dim(pose_frame))) names(pose_frame) else colnames(pose_frame)
  missing <- setdiff(cols, available)
  if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "), ".", call. = FALSE)
  values <- if (is.null(dim(pose_frame))) {
    as.numeric(unlist(pose_frame)[cols])
  } else {
    vapply(cols, function(cl) as.numeric(pose_frame[1, cl, drop = TRUE]), numeric(1))
  }
  matrix(values, ncol = 3, byrow = TRUE, dimnames = list(bodyparts, c("x", "y", "z")))
}

#' @rdname bodyparts_from_scheme
#' @export
get_skeleton <- function(pose_frame, scheme = SCHEME) {
  scheme <- .as_scheme(scheme)
  start <- get_points(pose_frame, scheme[, 1])
  end <- get_points(pose_frame, scheme[, 2])
  out <- array(NA_real_, c(nrow(scheme), 2, 3), dimnames = list(paste(scheme[, 1], scheme[, 2], sep = "-"),
                                                               c("start", "end"), c("x", "y", "z")))
  out[, 1, ] <- start
  out[, 2, ] <- end
  out
}

.as_scheme <- function(scheme) {
  if (is.list(scheme)) scheme <- do.call(rbind, scheme)
  scheme <- as.matrix(scheme)
  if (ncol(scheme) != 2) stop("`scheme` must have 2 columns (pairs of body parts).", call. = FALSE)
  scheme
}

# Columns of the coordinates along one axis ("_x", "_y" or "_z")
.axis_cols <- function(pose, suffix) grep(paste0(suffix, "$"), names(pose), value = TRUE)

#' Translate, Rotate and Center Poses
#'
#' \code{translate_pose()} adds an offset to the coordinates of all the body
#' parts, \code{rotate_pose()} applies a rotation matrix to them, and
#' \code{center_pose()} translates and rotates the poses so that, in a
#' reference frame, the tail base is above the origin and the tail
#' base-neck axis points towards +x (rotation around the vertical). As in
#' the Python implementation. The other columns are kept.
#'
#' @param pose Data frame of poses, one row per frame, with the columns
#'   \code{<bodypart>_x}, \code{_y} and \code{_z} (e.g.
#'   \code{read_example_data("example_pose")}).
#' @param x,y,z Offsets.
#' @param rotation 3 x 3 rotation matrix (applied to column vectors).
#' @param scheme Skeleton scheme (default \code{SCHEME}): the body parts to
#'   rotate.
#' @param how Reference frame: \code{"first"} (default), \code{"last"},
#'   \code{"middle"}, or its row number.
#'
#' @return The data frame of poses, transformed.
#'
#' @examples
#' \dontrun{
#' pose <- read_example_data("example_pose")
#' centered <- center_pose(pose[1001:1015, ], how = "last")
#' }
#'
#' @export
translate_pose <- function(pose, x = 0, y = 0, z = 0) {
  for (a in list(c("_x", x), c("_y", y), c("_z", z))) {
    cols <- .axis_cols(pose, a[1])
    pose[cols] <- pose[cols] + as.numeric(a[2])
  }
  pose
}

#' @rdname translate_pose
#' @export
rotate_pose <- function(pose, rotation, scheme = SCHEME) {
  for (bp in bodyparts_from_scheme(scheme)) {
    cols <- paste0(bp, c("_x", "_y", "_z"))
    xyz <- as.matrix(pose[cols]) %*% t(rotation)
    pose[cols] <- as.data.frame(xyz)
  }
  pose
}

#' @rdname translate_pose
#' @export
center_pose <- function(pose, scheme = SCHEME, how = "first") {
  n <- nrow(pose)
  i <- if (is.numeric(how)) {
    as.integer(how)
  } else {
    switch(as.character(how), first = 1L, last = n, middle = n %/% 2L + 1L,
           stop("`how` must be \"first\", \"last\", \"middle\" or a row number.", call. = FALSE))
  }
  pose <- translate_pose(pose, x = -pose$tailBase_x[i], y = -pose$tailBase_y[i])
  azim <- atan2(pose$neck_y[i] - pose$tailBase_y[i], pose$neck_x[i] - pose$tailBase_x[i])
  rotation <- matrix(c(cos(-azim), sin(-azim), 0, -sin(-azim), cos(-azim), 0, 0, 0, 1), 3)
  rotate_pose(pose, rotation, scheme = scheme)
}

#' Colors of the Skeleton Gradient
#'
#' Six colors from the snout to the tail, sampled from a matplotlib colormap
#' as \code{seaborn.color_palette(cmap, 6)} does (the Python implementation
#' uses \code{"autumn_r"} by default, its notebook \code{"winter_r"}).
#'
#' @param cmap \code{"autumn_r"} (default), \code{"autumn"}, \code{"winter_r"}
#'   or \code{"winter"}.
#' @param n Number of colors (default 6).
#'
#' @return A character vector of colors.
#'
#' @examples
#' skeleton_colors("winter_r")
#'
#' @export
skeleton_colors <- function(cmap = c("autumn_r", "autumn", "winter_r", "winter"), n = 6) {
  cmap <- match.arg(cmap)
  t <- seq_len(n) / (n + 1)  # seaborn drops both ends of the colormap
  if (endsWith(cmap, "_r")) t <- 1 - t
  if (startsWith(cmap, "autumn")) grDevices::rgb(1, t, 0) else grDevices::rgb(0, t, 1 - t / 2)
}

# The 3D scene of the skeleton plots ----

.skeleton_env <- new.env(parent = emptyenv())

#' Start a 3D Plot of Skeletons
#'
#' Opens a 3D scene (\code{imuAnalysis::new_plot_3d()}) fitted to poses, on
#' which \code{\link{plot_skeleton}()} and its variants draw. With
#' \code{engine = "base"} (default), a static plot (base graphics); with
#' \code{engine = "rgl"}, an interactive rgl window (needs the rgl package).
#' The three axes have the same scale; with the base engine, the plot is
#' zoomed on \code{pose}.
#'
#' @param pose Optional poses (data frame) whose body parts the scene should
#'   contain.
#' @param lim Range of the three axes (default: from \code{pose}, else
#'   \code{c(-0.15, 0.15)}).
#' @param engine \code{"base"} or \code{"rgl"}.
#' @param theta,phi Viewing angles, in degrees (azimuth and elevation).
#' @param scheme Skeleton scheme (default \code{SCHEME}).
#' @param ... Passed to \code{imuAnalysis::new_plot_3d()}, e.g. \code{main}.
#'
#' @return Invisibly, for the base engine, the viewing transformation matrix.
#'
#' @examples
#' \dontrun{
#' pose <- read_example_data("example_pose")
#' new_skeleton_plot(pose[1, ])
#' plot_skeleton_gradient(pose[1, ])
#' }
#'
#' @export
new_skeleton_plot <- function(pose = NULL, lim = NULL, engine = c("base", "rgl"), theta = 30, phi = 20,
                              scheme = SCHEME, ...) {
  engine <- match.arg(engine)
  if (is.null(lim)) {
    lim <- c(-0.15, 0.15)
    if (!is.null(pose)) {
      bps <- bodyparts_from_scheme(scheme)
      xyz <- lapply(c("_x", "_y", "_z"), function(s) unlist(pose[paste0(bps, s)]))
      r <- vapply(xyz, function(v) range(v, na.rm = TRUE), numeric(2))
      half <- max(r[2, ] - r[1, ]) / 2 * 1.1
      # one range for the three axes, around the centre of the poses
      lim <- list(x = mean(r[, 1]) + c(-half, half), y = mean(r[, 2]) + c(-half, half),
                  z = mean(r[, 3]) + c(-half, half))
    }
  }
  if (!is.list(lim)) lim <- list(x = lim, y = lim, z = lim)
  # imuAnalysis draws the scene around the origin: the poses are shifted by its centre
  center <- vapply(lim, mean, numeric(1))
  half <- max(vapply(lim, function(l) diff(l) / 2, numeric(1)))
  pmat <- imuAnalysis::new_plot_3d(engine = engine, theta = theta, phi = phi, lim = c(-half, half), ...)
  if (engine == "base" && !is.null(pose)) {
    # Zoom on the poses: the window of new_plot_3d() fits the whole cube
    bps <- bodyparts_from_scheme(scheme)
    P <- cbind(unlist(pose[paste0(bps, "_x")]), unlist(pose[paste0(bps, "_y")]), unlist(pose[paste0(bps, "_z")]))
    P <- sweep(P[stats::complete.cases(P), , drop = FALSE], 2, center)
    if (nrow(P)) {
      p <- grDevices::trans3d(P[, 1], P[, 2], P[, 3], pmat)
      mid <- c(mean(range(p$x)), mean(range(p$y)))
      half_x <- diff(range(p$x)) / 2 * 1.1 + 1e-9
      half_y <- diff(range(p$y)) / 2 * 1.1 + 1e-9
      graphics::plot.window(xlim = mid[1] + c(-half_x, half_x), ylim = mid[2] + c(-half_y, half_y), asp = 1)
    }
  }
  assign("scene", list(engine = engine, pmat = pmat, center = center), envir = .skeleton_env)
  invisible(pmat)
}

.skeleton_scene <- function(pose_frame, scheme) {
  scene <- if (exists("scene", envir = .skeleton_env)) get("scene", envir = .skeleton_env) else NULL
  if (is.null(scene) || (scene$engine == "base" && grDevices::dev.cur() == 1)) {
    new_skeleton_plot(pose_frame, scheme = scheme)
    scene <- get("scene", envir = .skeleton_env)
  }
  scene
}

.draw_points <- function(P, col, cex, scene) {
  P <- sweep(P, 2, scene$center)
  if (scene$engine == "rgl") {
    rgl::points3d(P, col = col, size = 5 * cex)
  } else {
    p <- grDevices::trans3d(P[, 1], P[, 2], P[, 3], scene$pmat)
    graphics::points(p$x, p$y, col = col, pch = 16, cex = cex)
  }
}

.draw_segments <- function(S, col, lwd, scene) {
  A <- sweep(S[, 1, , drop = TRUE], 2, scene$center)
  B <- sweep(S[, 2, , drop = TRUE], 2, scene$center)
  if (scene$engine == "rgl") {
    seg <- matrix(t(cbind(A, B)), ncol = 3, byrow = TRUE)
    rgl::segments3d(seg, col = rep(col, each = 2), lwd = lwd)
  } else {
    a <- grDevices::trans3d(A[, 1], A[, 2], A[, 3], scene$pmat)
    b <- grDevices::trans3d(B[, 1], B[, 2], B[, 3], scene$pmat)
    graphics::segments(a$x, a$y, b$x, b$y, col = col, lwd = lwd)
  }
}

#' Plot Skeletons in 3D
#'
#' Draw the skeleton of one frame on the current skeleton scene (see
#' \code{\link{new_skeleton_plot}()}, opened if needed):
#' \code{plot_skeleton()} in one color, \code{plot_skeleton_gradient()} with
#' colors from the snout to the tail, and
#' \code{plot_skeleton_gradient_timeseries()} overlays the skeletons of
#' several frames, more and more opaque, the last one opaque (after Weinreb
#' et al., 2024, figure 6k). As in the Python implementation.
#'
#' @param pose_frame One frame: a one-row data frame or a named vector.
#' @param pose Data frame of poses, one row per frame.
#' @param scheme Skeleton scheme (default \code{SCHEME}).
#' @param col Color of \code{plot_skeleton()}.
#' @param colors Six colors from the snout to the tail (default
#'   \code{skeleton_colors("autumn_r")}).
#' @param alpha Opacity.
#' @param alpha_vmin,alpha_vmax Opacity of the first and second-to-last
#'   frames of \code{plot_skeleton_gradient_timeseries()} (defaults 0.1 and
#'   0.4).
#' @param cex,lwd Size of the joints and width of the bones.
#'
#' @return Invisibly \code{NULL}.
#'
#' @references Weinreb, C., et al. (2024). Keypoint-MoSeq: parsing behavior by
#'   linking point tracking to pose dynamics. Nature Methods, 21, 1329-1339.
#'
#' @examples
#' \dontrun{
#' pose <- read_example_data("example_pose")
#' new_skeleton_plot(pose[1, ])
#' plot_skeleton_gradient(pose[1, ], colors = skeleton_colors("winter_r"))
#'
#' centered <- center_pose(pose[1001:1015, ], how = "last")
#' new_skeleton_plot(centered, phi = 30)
#' plot_skeleton_gradient_timeseries(centered, colors = skeleton_colors("winter_r"), alpha_vmin = 0.01)
#' }
#'
#' @name plot_skeleton
#' @export
plot_skeleton <- function(pose_frame, scheme = SCHEME, col = "black", alpha = 1, cex = 1, lwd = 2) {
  scheme <- .as_scheme(scheme)
  scene <- .skeleton_scene(pose_frame, scheme)
  col <- grDevices::adjustcolor(col, alpha.f = alpha)
  .draw_segments(get_skeleton(pose_frame, scheme), col, lwd, scene)
  .draw_points(get_points(pose_frame, bodyparts_from_scheme(scheme)), col, cex, scene)
  invisible(NULL)
}

#' @rdname plot_skeleton
#' @export
plot_skeleton_gradient <- function(pose_frame, scheme = SCHEME, colors = skeleton_colors(), alpha = 1,
                                   cex = 1, lwd = 2) {
  scheme <- .as_scheme(scheme)
  scene <- .skeleton_scene(pose_frame, scheme)
  bones <- paste(scheme[, 1], scheme[, 2], sep = "-")
  bodyparts <- bodyparts_from_scheme(scheme)
  bone_col <- grDevices::adjustcolor(colors[.BONE_COLOR_IDX[bones]], alpha.f = alpha)
  part_col <- grDevices::adjustcolor(colors[.BODYPART_COLOR_IDX[bodyparts]], alpha.f = alpha)
  .draw_segments(get_skeleton(pose_frame, scheme), bone_col, lwd, scene)
  .draw_points(get_points(pose_frame, bodyparts), part_col, cex, scene)
  invisible(NULL)
}

#' @rdname plot_skeleton
#' @export
plot_skeleton_gradient_timeseries <- function(pose, scheme = SCHEME, colors = skeleton_colors(),
                                              alpha_vmin = 0.1, alpha_vmax = 0.4, cex = 1, lwd = 2) {
  n <- nrow(pose)
  alpha <- c(seq(alpha_vmin, alpha_vmax, length.out = n - 1), 1)
  if (n == 1) alpha <- 1
  for (i in seq_len(n)) {
    plot_skeleton_gradient(pose[i, , drop = FALSE], scheme = scheme, colors = colors,
                           alpha = alpha[i], cex = cex, lwd = lwd)
  }
  invisible(NULL)
}
