WITH scoped AS (
  SELECT donor, cohort, label, depth, PDE5A, KCNMB1
  FROM cells
  WHERE tissue = 'CC' AND broad = 'SMC' AND label IN ('CC SMC', 'Vessel SMC')
),
donors AS (
  SELECT DISTINCT donor, cohort FROM scoped
),
eligible AS (
  SELECT donor, cohort, label, depth, PDE5A > 0 AS pde5a_detected, KCNMB1 > 0 AS kcnmb1_detected
  FROM scoped
  WHERE PDE5A IS NOT NULL AND KCNMB1 IS NOT NULL
),
depth_ranks AS (
  SELECT *,
    RANK() OVER (PARTITION BY donor ORDER BY depth) AS first_depth_rank,
    COUNT(*) OVER (PARTITION BY donor, depth) AS tied_depth_n,
    COUNT(*) OVER (PARTITION BY donor) AS donor_depth_n
  FROM eligible
  WHERE depth IS NOT NULL
),
analysis_cells AS (
  SELECT donor, cohort, label, pde5a_detected, kcnmb1_detected, 0 AS depth_tertile
  FROM eligible
  UNION ALL
  SELECT donor, cohort, label, pde5a_detected, kcnmb1_detected,
    1 + CAST(3.0 * (first_depth_rank - 1 + 0.5 * tied_depth_n) / donor_depth_n AS INTEGER)
  FROM depth_ranks
),
arm_counts AS (
  SELECT donor, cohort, depth_tertile,
    COUNT(*) FILTER (WHERE label = 'CC SMC' AND pde5a_detected = 1) AS cc_pos_n,
    COUNT(*) FILTER (WHERE label = 'CC SMC' AND pde5a_detected = 0) AS cc_neg_n,
    COUNT(*) FILTER (WHERE label = 'Vessel SMC' AND pde5a_detected = 1) AS vessel_pos_n,
    COUNT(*) FILTER (WHERE label = 'Vessel SMC' AND pde5a_detected = 0) AS vessel_neg_n,
    COUNT(*) FILTER (WHERE label = 'CC SMC' AND pde5a_detected = 1 AND kcnmb1_detected = 1) AS cc_pos_joint_n,
    COUNT(*) FILTER (WHERE label = 'CC SMC' AND pde5a_detected = 0 AND kcnmb1_detected = 1) AS cc_neg_kcnmb1_n,
    COUNT(*) FILTER (WHERE label = 'Vessel SMC' AND pde5a_detected = 1 AND kcnmb1_detected = 1) AS vessel_pos_joint_n,
    COUNT(*) FILTER (WHERE label = 'Vessel SMC' AND pde5a_detected = 0 AND kcnmb1_detected = 1) AS vessel_neg_kcnmb1_n
  FROM analysis_cells
  GROUP BY donor, cohort, depth_tertile
),
weighted_arms AS (
  SELECT *, MIN(cc_pos_n, cc_neg_n, vessel_pos_n, vessel_neg_n) AS smallest_arm_n
  FROM arm_counts
),
gaps AS (
  SELECT *,
    CASE WHEN smallest_arm_n >= 10 THEN
      100.0 * (1.0 * cc_pos_joint_n / cc_pos_n - 1.0 * cc_neg_kcnmb1_n / cc_neg_n)
    END AS cc_gap_pp,
    CASE WHEN smallest_arm_n >= 10 THEN
      100.0 * (1.0 * vessel_pos_joint_n / vessel_pos_n - 1.0 * vessel_neg_kcnmb1_n / vessel_neg_n)
    END AS vessel_gap_pp
  FROM weighted_arms
),
standardized AS (
  SELECT donor, cohort,
    SUM(cc_pos_n) AS cc_pos_retained_n,
    SUM(cc_neg_n) AS cc_neg_retained_n,
    SUM(vessel_pos_n) AS vessel_pos_retained_n,
    SUM(vessel_neg_n) AS vessel_neg_retained_n,
    SUM(smallest_arm_n * cc_gap_pp) / SUM(smallest_arm_n) AS cc_gap_pp,
    SUM(smallest_arm_n * vessel_gap_pp) / SUM(smallest_arm_n) AS vessel_gap_pp
  FROM gaps
  WHERE depth_tertile > 0 AND smallest_arm_n >= 10
  GROUP BY donor, cohort
)
SELECT d.donor, d.cohort,
  COALESCE(r.cc_pos_n, 0) AS cc_pde5a_detected_eligible_n,
  COALESCE(r.cc_neg_n, 0) AS cc_pde5a_nondetected_eligible_n,
  COALESCE(r.vessel_pos_n, 0) AS vessel_pde5a_detected_eligible_n,
  COALESCE(r.vessel_neg_n, 0) AS vessel_pde5a_nondetected_eligible_n,
  COALESCE(s.cc_pos_retained_n, 0) AS cc_pde5a_detected_depth_retained_n,
  COALESCE(s.cc_neg_retained_n, 0) AS cc_pde5a_nondetected_depth_retained_n,
  COALESCE(s.vessel_pos_retained_n, 0) AS vessel_pde5a_detected_depth_retained_n,
  COALESCE(s.vessel_neg_retained_n, 0) AS vessel_pde5a_nondetected_depth_retained_n,
  r.cc_gap_pp AS cc_raw_gap_pp,
  r.vessel_gap_pp AS vessel_raw_gap_pp,
  r.cc_gap_pp - r.vessel_gap_pp AS cc_minus_vessel_raw_gap_pp,
  s.cc_gap_pp AS cc_depth_standardized_gap_pp,
  s.vessel_gap_pp AS vessel_depth_standardized_gap_pp,
  s.cc_gap_pp - s.vessel_gap_pp AS cc_minus_vessel_depth_standardized_gap_pp
FROM donors AS d
LEFT JOIN gaps AS r ON r.donor = d.donor AND r.cohort = d.cohort AND r.depth_tertile = 0
LEFT JOIN standardized AS s ON s.donor = d.donor AND s.cohort = d.cohort
ORDER BY d.donor