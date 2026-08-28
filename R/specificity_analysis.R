classify_specificity <- function(dr_dm_supported, dr_dn_supported, dr_dpn_supported,
                                 complication_fpr_high, coverage_adequate = TRUE,
                                 direction_stable = TRUE) {
  if (!coverage_adequate) return("insufficient evidence")
  if (!direction_stable) return("unstable/non-transportable")
  if (!dr_dm_supported) return("general diabetes signal")
  if (isTRUE(complication_fpr_high) || !isTRUE(dr_dn_supported) || !isTRUE(dr_dpn_supported)) {
    return("shared microvascular-complication signal")
  }
  "DR-specific candidate"
}
