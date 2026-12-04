# ============================================================
# Package installation and version management
# ============================================================

# Ensure BiocManager is available
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# Ensure remotes is available (for specific CRAN versions)
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}

# ------------------------------------------------------------
# Define versions
# ------------------------------------------------------------

# Bioconductor release version
bioc_version <- "3.22"

# Bioconductor packages
bioc_pkgs <- c(
  "DESeq2",
  "apeglm",
  "clusterProfiler"
)

# CRAN packages and their required versions
# Use NULL for the latest available version
cran_pkgs <- list(
  pheatmap = "1.0.13",
  ashr = "2.2.63",
  ggrepel = "0.9.8",
  tidyverse = NULL
)

# ------------------------------------------------------------
# Helper: Install CRAN packages
# ------------------------------------------------------------

install_cran_packages <- function(pkgs) {

  if (is.null(pkgs) || length(pkgs) == 0) {
    message("No CRAN packages specified. Skipping.")
    return(invisible(NULL))
  }

  installed <- installed.packages()

  for (pkg in names(pkgs)) {

    required_version <- pkgs[[pkg]]

    if (pkg %in% rownames(installed)) {

      current_version <- installed[pkg, "Version"]

      if (is.null(required_version) ||
          current_version == required_version) {

        message(sprintf(
          "%s: already installed (version %s).",
          pkg, current_version
        ))

        next
      }

      message(sprintf(
        "%s: version mismatch (installed: %s; required: %s).",
        pkg, current_version, required_version
      ))

    } else {

      message(sprintf("%s: not installed.", pkg))
    }

    # Install requested version
    if (is.null(required_version)) {

      install.packages(pkg)

    } else {

      remotes::install_version(
        pkg,
        version = required_version,
        upgrade = "never"
      )
    }

    # Verify installation
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop(sprintf("Installation failed for package: %s", pkg))
    }

    new_version <- as.character(packageVersion(pkg))

    if (!is.null(required_version) &&
        new_version != required_version) {

      stop(sprintf(
        "Version mismatch for %s: expected %s, installed %s.",
        pkg, required_version, new_version
      ))
    }

    message(sprintf(
      "%s: successfully installed (version %s).",
      pkg, new_version
    ))
  }

  invisible(NULL)
}

# ------------------------------------------------------------
# Install Bioconductor packages
# ------------------------------------------------------------

if (length(bioc_pkgs) > 0) {

  message(sprintf(
    "Installing Bioconductor release %s",
    bioc_version
  ))

  BiocManager::install(
    bioc_pkgs,
    version = bioc_version,
    update = FALSE,
    ask = FALSE
  )

} else {

  message("No Bioconductor packages specified. Skipping.")
}

# ------------------------------------------------------------
# Install CRAN packages
# ------------------------------------------------------------

install_cran_packages(cran_pkgs)

# ------------------------------------------------------------
# Optional: Load packages
# ------------------------------------------------------------

# all_pkgs <- c(bioc_pkgs, names(cran_pkgs))
# invisible(lapply(all_pkgs, library, character.only = TRUE))
