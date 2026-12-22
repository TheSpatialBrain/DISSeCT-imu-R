#' dissect: Decomposition of Inertial Sequences by Segmentation and Clustering in Tandem
#'
#' R implementation of DISSeCT (Fayat et al., PLoS Biology, 2025), ported
#' from the Python implementation
#' (\url{https://github.com/TheSpatialBrain/DISSeCT-imu-python}, originally
#' \url{https://github.com/rfayat/DISSeCT} by Romain Fayat). The pipeline:
#' \enumerate{
#'   \item attitude estimation, with the AHRS filters of \pkg{imuAnalysis}
#'         (\code{imuAnalysis::ekf()}, \code{gravity_in_sensor_frame()});
#'   \item segmentation by kernel change point detection;
#'   \item features of each segment, kinematic and time-frequency;
#'   \item clustering of the segments into behavioural motifs.
#' }
#' The example data of the article (\code{example_data_files}) are
#' downloaded from the Python repository with
#' \code{download_example_data()} and read with \code{read_example_data()}.
#'
#' General functions for inertial data (filters, angles, sphere maps and 3D
#' plots) come from \pkg{imuAnalysis}
#' (\url{https://github.com/TheSpatialBrain/IMU-analysis}).
#'
#' @keywords internal
#' @useDynLib dissect, .registration = TRUE
#' @importFrom Rcpp sourceCpp
"_PACKAGE"
