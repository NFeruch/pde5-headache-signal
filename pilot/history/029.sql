WITH eligible AS (
  SELECT donor, cohort, label, depth, PRKG1 > 0 AS prkg1_detected, MRVI1 > 0 AS mrvi1_detected
  FROM cells
  WHERE tissue = 'CC' AND cohort IN ('Normal', 'ED') AND broad = 'SMC'
    AND label IN ('CC SMC', 'Vessel SMC') AND PRKG1 IS NOT NULL AND MRVI1 IS NOT NULL
), depth_order AS (
  SELECT donor, depth,
    ROW_NUMBER() OVER (PARTITION BY donor ORDER BY depth) AS depth_position,
    COUNT(*) OVER (PARTITION BY donor) AS depth_n
  FROM eligible
  WHERE depth IS NOT NULL
), depth_cutoffs AS (
  SELECT donor,
    MIN(CASE WHEN 3.0 * depth_position >= depth_n THEN depth END) AS lower_cutoff,
    MIN(CASE WHEN 3.0 * depth_position >= 2.0 * depth_n THEN depth END) AS upper_cutoff
  FROM depth_order
  GROUP BY donor
), analysis_cells AS (
  SELECT donor, cohort, label, prkg1_detected, mrvi1_detected, 0 AS depth_tertile
  FROM eligible
  UNION ALL
  SELECT e.donor, e.cohort, e.label, e.prkg1_detected, e.mrvi1_detected,
    CASE WHEN e.depth <= d.lower_cutoff THEN 1 WHEN e.depth <= d.upper_cutoff THEN 2 ELSE 3 END
  FROM eligible AS e
  JOIN depth_cutoffs AS d ON d.donor = e.donor
  WHERE e.depth IS NOT NULL
), arms AS (
  SELECT donor, MIN(cohort) AS cohort, depth_tertile,
    COUNT(CASE WHEN label = 'CC SMC' AND prkg1_detected = 1 THEN 1 END) AS cc_detected_n,
    COUNT(CASE WHEN label = 'CC SMC' AND prkg1_detected = 0 THEN 1 END) AS cc_zero_n,
    COUNT(CASE WHEN label = 'Vessel SMC' AND prkg1_detected = 1 THEN 1 END) AS vessel_detected_n,
    COUNT(CASE WHEN label = 'Vessel SMC' AND prkg1_detected = 0 THEN 1 END) AS vessel_zero_n,
    AVG(CASE WHEN label = 'CC SMC' AND prkg1_detected = 1 THEN mrvi1_detected END) AS cc_detected_rate,
    AVG(CASE WHEN label = 'CC SMC' AND prkg1_detected = 0 THEN mrvi1_detected END) AS cc_zero_rate,
    AVG(CASE WHEN label = 'Vessel SMC' AND prkg1_detected = 1 THEN mrvi1_detected END) AS vessel_detected_rate,
    AVG(CASE WHEN label = 'Vessel SMC' AND prkg1_detected = 0 THEN mrvi1_detected END) AS vessel_zero_rate
  FROM analysis_cells
  GROUP BY donor, depth_tertile
), gaps AS (
  SELECT *,
    CASE WHEN MIN(cc_detected_n, cc_zero_n, vessel_detected_n, vessel_zero_n) >= 10
      THEN 100.0 * (cc_detected_rate - cc_zero_rate) END AS cc_gap_pp,
    CASE WHEN MIN(cc_detected_n, cc_zero_n, vessel_detected_n, vessel_zero_n) >= 10
      THEN 100.0 * (vessel_detected_rate - vessel_zero_rate) END AS vessel_gap_pp
  FROM arms
), adjusted AS (
  SELECT donor, COUNT(*) AS retained_depth_tertiles,
    SUM(cc_detected_n) AS cc_detected_n, SUM(cc_zero_n) AS cc_zero_n,
    SUM(vessel_detected_n) AS vessel_detected_n, SUM(vessel_zero_n) AS vessel_zero_n,
    AVG(cc_gap_pp) AS cc_gap_pp, AVG(vessel_gap_pp) AS vessel_gap_pp
  FROM gaps
  WHERE depth_tertile > 0 AND cc_gap_pp IS NOT NULL
  GROUP BY donor
)
SELECT r.donor, r.cohort, COUNT(*) OVER () AS donors_with_eligible_cells,
  r.cc_detected_n AS eligible_cc_prkg1_detected_n, r.cc_zero_n AS eligible_cc_prkg1_zero_n,
  r.vessel_detected_n AS eligible_vessel_prkg1_detected_n, r.vessel_zero_n AS eligible_vessel_prkg1_zero_n,
  COALESCE(a.cc_detected_n, 0) AS retained_cc_prkg1_detected_n, COALESCE(a.cc_zero_n, 0) AS retained_cc_prkg1_zero_n,
  COALESCE(a.vessel_detected_n, 0) AS retained_vessel_prkg1_detected_n, COALESCE(a.vessel_zero_n, 0) AS retained_vessel_prkg1_zero_n,
  COALESCE(a.retained_depth_tertiles, 0) AS retained_depth_tertiles,
  r.cc_gap_pp AS raw_cc_mrvi1_gap_pp, r.vessel_gap_pp AS raw_vessel_mrvi1_gap_pp,
  r.cc_gap_pp - r.vessel_gap_pp AS raw_cc_minus_vessel_pp,
  a.cc_gap_pp AS adjusted_cc_mrvi1_gap_pp, a.vessel_gap_pp AS adjusted_vessel_mrvi1_gap_pp,
  a.cc_gap_pp - a.vessel_gap_pp AS adjusted_cc_minus_vessel_pp
FROM gaps AS r
LEFT JOIN adjusted AS a ON a.donor = r.donor
WHERE r.depth_tertile = 0
ORDER BY r.donor
LIMIT 50;