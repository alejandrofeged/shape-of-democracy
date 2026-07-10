-- Layer C — GDELT country-country interaction network
-- Aggregates monthly country-pair event counts weighted by Goldstein score.
-- Use: directed graph over countries, weight = sum(GoldsteinScale * |events|).
-- Output: ~ year * month * country-pair rows.
-- Estimated BigQuery cost on full GDELT v2 (2015 onward): ~2 USD per run.
-- Restrict to MonthYear >= 201501 for the post-v2 stable measurement regime.

SELECT
  CAST(SUBSTR(CAST(MonthYear AS STRING), 1, 4) AS INT64) AS year,
  CAST(SUBSTR(CAST(MonthYear AS STRING), 5, 2) AS INT64) AS month,
  Actor1CountryCode AS actor1,
  Actor2CountryCode AS actor2,
  COUNT(*) AS n_events,
  AVG(GoldsteinScale) AS mean_goldstein,
  SUM(CASE WHEN GoldsteinScale < 0 THEN 1 ELSE 0 END) AS n_conflict,
  SUM(CASE WHEN GoldsteinScale > 0 THEN 1 ELSE 0 END) AS n_cooperation
FROM `gdelt-bq.full.events`
WHERE MonthYear >= 201501
  AND Actor1CountryCode IS NOT NULL
  AND Actor2CountryCode IS NOT NULL
  AND Actor1CountryCode != Actor2CountryCode
  AND GoldsteinScale IS NOT NULL
GROUP BY year, month, actor1, actor2
HAVING n_events >= 5
ORDER BY year, month, actor1, actor2;
