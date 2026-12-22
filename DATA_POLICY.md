# Data policy
Tier 0, in the zip: code, configs, registry, manifest, manuscript, figure
source data, metrics, small simulated data. Target under 100 MB.
Tier 1, processed features: gene-program scores, cell-type proportions, CNV
scores, graph edges, coordinates, labels. Local disk or compute server.
Tier 2, raw public data: FASTQ, vendor bundles, whole-slide images, full
HEST-1k (around 1 TB). Never in the zip; recreated by download scripts from
the registry with accession, date and checksum recorded.
Pilot first: HER2ST plus one colorectal section. Pan-cancer phase uses a
curated subset only, with exclusion reasons recorded.
