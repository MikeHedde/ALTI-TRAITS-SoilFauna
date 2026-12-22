#!/usr/bin/env bash
# Public fixed regional envelope, not private station coordinate requests.
# Requires GDAL CLI, curl. Retain the output raster manifest and extracted values.
set -euo pipefail
out="${1:?Usage: fetch_environment_rasters.sh /private/rasters}"
mkdir -p "$out"
export GDAL_DISABLE_READDIR_ON_OPEN=EMPTY_DIR GDAL_HTTP_TIMEOUT=40
export CPL_VSIL_CURL_CHUNK_SIZE=1048576 CPL_VSIL_CURL_CACHE_SIZE=67108864
for i in 1 4 12 15 17; do
 f="$out/CHELSA_bio${i}_fr.tif"
 u="https://os.zhdk.cloud.switch.ch/chelsav2/GLOBAL/climatologies/1981-2010/bio/CHELSA_bio${i}_1981-2010_V.2.1.tif"
 if ! test -s "$f"; then
   gdal_translate -q -of GTiff -projwin -6 52 10 41 -co COMPRESS=DEFLATE -co TILED=YES "/vsicurl/$u" "$f.part"
   gdalinfo "$f.part" >/dev/null; mv "$f.part" "$f"
 fi
done
# Native 250 m grid, fixed conservative Homolosine envelope of metropolitan France.
for v in phh2o soc clay; do
 for d in 0-5cm 5-15cm 15-30cm; do
  f="$out/${v}_${d}_mean_fr.tif"
  if ! test -s "$f"; then
   curl -fLsS --max-time 180 --get 'https://maps.isric.org/mapserv' --data-urlencode "map=/map/$v.map" --data 'SERVICE=WCS' --data 'VERSION=2.0.1' --data 'REQUEST=GetCoverage' --data "COVERAGEID=${v}_${d}_mean" --data 'FORMAT=GEOTIFF_INT16' --data-urlencode 'SUBSET=X(250000,1900000)' --data-urlencode 'SUBSET=Y(4500000,5800000)' --data-urlencode 'SUBSETTINGCRS=http://www.opengis.net/def/crs/EPSG/0/152160' --data-urlencode 'OUTPUTCRS=http://www.opengis.net/def/crs/EPSG/0/152160' -o "$f.part"
   gdalinfo "$f.part" >/dev/null; mv "$f.part" "$f"
  fi
 done
done
echo "PUBLIC RASTERS READY"
