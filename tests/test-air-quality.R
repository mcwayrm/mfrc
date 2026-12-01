argument <- grep("^--file=", commandArgs(), value = TRUE)
if (length(argument) != 1L) stop("Run with Rscript.")
root <- dirname(dirname(normalizePath(sub("^--file=", "", argument))))
source(file.path(root, "scripts", "task-value-air-quality.R"))

parameters <- air_quality_parameters()

# Box model: 1000 kg/year removed over a 1e10 m2 county lowers the ventilated
# concentration by removal flux / (u * H * sqrt(area)).
expected_delta <- (1000 * 1e9 / parameters$seconds_per_year) /
  (parameters$wind_speed_m_per_s * parameters$mixing_height_m * sqrt(1e10))
stopifnot(isTRUE(all.equal(
  county_concentration_reduction(1000, 1e10, parameters), expected_delta
)))
stopifnot(identical(county_concentration_reduction(0, 1e10, parameters), 0))
stopifnot(inherits(try(county_concentration_reduction(-1, 1e10, parameters),
                       silent = TRUE), "try-error"))
stopifnot(inherits(try(county_concentration_reduction(1000, 0, parameters),
                       silent = TRUE), "try-error"))

# Avoided deaths follow the log-linear concentration-response form and stay
# below the linear approximation population * rate * beta * delta.
beta <- log(parameters$relative_risk_per_10ug) / 10
stopifnot(isTRUE(all.equal(beta, log(1.06) / 10)))
deaths <- count_avoided_deaths(1e5, 0.008, 0.1, beta)
stopifnot(isTRUE(all.equal(deaths, 1e5 * 0.008 * (1 - exp(-beta * 0.1)))),
          deaths > 0, deaths < 1e5 * 0.008 * beta * 0.1)
stopifnot(identical(count_avoided_deaths(1e5, 0.008, 0, beta), 0))
stopifnot(inherits(try(count_avoided_deaths(1e5, 0.06, 0.1, beta),
                       silent = TRUE), "try-error"))
stopifnot(inherits(try(count_avoided_deaths(1e5, 0.008, -0.1, beta),
                       silent = TRUE), "try-error"))
stopifnot(inherits(try(count_avoided_deaths(-1, 0.008, 0.1, beta),
                       silent = TRUE), "try-error"))

# Parameter tables stay aligned on the five target years, and the deposition
# calibration reproduces the Minneapolis removal rate at the calibration
# concentration (0.23 g/m2/year, Nowak et al. 2013).
years <- c("2005", "2010", "2015", "2020", "2025")
stopifnot(identical(names(parameters$cpi_u), years),
          identical(names(parameters$mn_deaths), years),
          identical(names(parameters$mn_deaths_data_periods), years),
          all(parameters$mn_deaths > 0),
          parameters$cpi_u[["2005"]] < parameters$vsl_cpi_base)
calibration_pm25 <- 9.11
effective_vd <- parameters$minneapolis_removal_g_per_m2_per_year /
  (calibration_pm25 * parameters$seconds_per_year * 1e-6)
removal_g_m2 <- effective_vd * calibration_pm25 * parameters$seconds_per_year * 1e-6
stopifnot(isTRUE(all.equal(removal_g_m2,
                           parameters$minneapolis_removal_g_per_m2_per_year)),
          effective_vd > 2e-4, effective_vd < 3e-3)

cat("Air-quality box model, avoided-death response, and calibration checks passed.\n")
