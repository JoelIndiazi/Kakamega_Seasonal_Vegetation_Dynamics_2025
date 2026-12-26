
/***************************************************************
 ASSESSMENT AND MAPPING OF SEASONAL VEGETATION DYNAMICS
 USING SENTINEL-2 AND GOOGLE EARTH ENGINE IN KAKAMEGA
 COUNTY, KENYA (2025).

 DATASET:
 Sentinel-2 Surface Reflectance Harmonized
 Cloud Probability Dataset

 STUDY PERIODS:
 Period 1: March-May 2025
 Period 2: June-August 2025
 Period 3: September-November 2025

 ANALYSIS:
 1. County boundary extraction
 2. Sentinel-2 image acquisition
 3. Cloud masking
 4. Seasonal image compositing
 5. Vegetation indices
 6. NDVI greenness classification
 7. NDVI area statistics
 8. Seasonal NDVI change detection
 9. Change area statistics
 10. Export maps and tables
****************************************************************/


// =============================================================
// STEP 1: EXTRACT KAKAMEGA COUNTY BOUNDARY
// =============================================================

var admin = ee.FeatureCollection(
  'FAO/GAUL_SIMPLIFIED_500m/2025/level1'
);

var kenya = admin.filter(
  ee.Filter.eq('GAUL0_NAME', 'Kenya')
);

var kakamega = kenya.filter(
  ee.Filter.eq('GAUL1_NAME', 'Kakamega')
);

var studyArea = kakamega.geometry();

Map.centerObject(studyArea, 9);

Map.addLayer(
  kakamega,
  {color: 'red'},
  'Kakamega County Boundary'
);

print('KAKAMEGA COUNTY BOUNDARY', kakamega);
print('STUDY AREA', studyArea);


// =============================================================
// STEP 2: LOAD SENTINEL-2 AND CLOUD PROBABILITY DATA
// =============================================================

// Study period
var startDate = '2025-03-01';
var endDate = '2025-12-01';

// Sentinel-2 Surface Reflectance
var s2 = ee.ImageCollection(
  'COPERNICUS/S2_SR_HARMONIZED'
)
.filterBounds(studyArea)
.filterDate(startDate, endDate);

// Cloud probability collection
var cloudProbability = ee.ImageCollection(
  'COPERNICUS/S2_CLOUD_PROBABILITY'
)
.filterBounds(studyArea)
.filterDate(startDate, endDate);

// Print original collection sizes
print('SENTINEL-2 IMAGE COUNT', s2.size());

print(
  'CLOUD PROBABILITY IMAGE COUNT',
  cloudProbability.size()
);


// =============================================================
// STEP 3: JOIN SENTINEL-2 WITH CLOUD PROBABILITY DATA
// =============================================================

var joined = ee.Join.saveFirst('cloud_prob').apply({
  primary: s2,
  secondary: cloudProbability,
  condition: ee.Filter.equals({
    leftField: 'system:index',
    rightField: 'system:index'
  })
});

// Retain only images with matching cloud probability data
var matchedCollection = ee.ImageCollection(joined)
  .filter(ee.Filter.notNull(['cloud_prob']));


// =============================================================
// STEP 4: CLOUD MASKING
// =============================================================

function maskClouds(image) {

  var cloudProb = ee.Image(
    image.get('cloud_prob')
  ).select('probability');

  var scl = image.select('SCL');

  // Cloud probability threshold
  var cloudMask = cloudProb.lt(40);

  // Remove unwanted Sentinel-2 scene classification classes
  var sclMask = scl.neq(1)
    .and(scl.neq(3))
    .and(scl.neq(8))
    .and(scl.neq(9))
    .and(scl.neq(10))
    .and(scl.neq(11));

  // Apply masks
  return image
    .updateMask(cloudMask)
    .updateMask(sclMask)
    .copyProperties(image, [
      'system:time_start',
      'system:index'
    ]);
}

// Apply cloud masking
var cleanCollection = matchedCollection.map(maskClouds);

print(
  'CLOUD-FREE SENTINEL-2 IMAGE COUNT',
  cleanCollection.size()
);


// =============================================================
// STEP 5: CREATE THREE SEASONAL COMPOSITES
// =============================================================

// PERIOD 1: MARCH-MAY 2025
var period1 = cleanCollection
  .filterDate('2025-03-01', '2025-06-01')
  .median()
  .clip(studyArea);

// PERIOD 2: JUNE-AUGUST 2025
var period2 = cleanCollection
  .filterDate('2025-06-01', '2025-09-01')
  .median()
  .clip(studyArea);

// PERIOD 3: SEPTEMBER-NOVEMBER 2025
var period3 = cleanCollection
  .filterDate('2025-09-01', '2025-12-01')
  .median()
  .clip(studyArea);

// Visualize seasonal composites using true colour
var trueColour = {
  bands: ['B4', 'B3', 'B2'],
  min: 0,
  max: 3000
};

Map.addLayer(
  period1,
  trueColour,
  'True Colour March-May',
  false
);

Map.addLayer(
  period2,
  trueColour,
  'True Colour June-August',
  false
);

Map.addLayer(
  period3,
  trueColour,
  'True Colour September-November',
  false
);

print('PERIOD 1 COMPOSITE', period1);
print('PERIOD 2 COMPOSITE', period2);
print('PERIOD 3 COMPOSITE', period3);


// =============================================================
// STEP 6: CALCULATE VEGETATION INDICES
// =============================================================

// Sentinel-2 surface reflectance scaling factor
// Divide by 10000 before EVI and SAVI calculations.

function calculateIndices(image) {

  var scaled = image.divide(10000);

  // NDVI
  var ndvi = scaled
    .normalizedDifference(['B8', 'B4'])
    .rename('NDVI');

  // EVI
  var evi = scaled.expression(
    '2.5 * ((NIR - RED) / ' +
    '(NIR + 6 * RED - 7.5 * BLUE + 1))',
    {
      NIR: scaled.select('B8'),
      RED: scaled.select('B4'),
      BLUE: scaled.select('B2')
    }
  ).rename('EVI');

  // NDRE
  var ndre = scaled
    .normalizedDifference(['B8A', 'B5'])
    .rename('NDRE');

  // NDMI
  var ndmi = scaled
    .normalizedDifference(['B8', 'B11'])
    .rename('NDMI');

  // SAVI
  var savi = scaled.expression(
    '1.5 * ((NIR - RED) / (NIR + RED + 0.5))',
    {
      NIR: scaled.select('B8'),
      RED: scaled.select('B4')
    }
  ).rename('SAVI');

  return ndvi
    .addBands(evi)
    .addBands(ndre)
    .addBands(ndmi)
    .addBands(savi);
}


// Calculate all indices for each period
var indices1 = calculateIndices(period1);
var indices2 = calculateIndices(period2);
var indices3 = calculateIndices(period3);


// Extract individual vegetation indices
var ndvi1 = indices1.select('NDVI');
var ndvi2 = indices2.select('NDVI');
var ndvi3 = indices3.select('NDVI');

var evi1 = indices1.select('EVI');
var evi2 = indices2.select('EVI');
var evi3 = indices3.select('EVI');

var ndre1 = indices1.select('NDRE');
var ndre2 = indices2.select('NDRE');
var ndre3 = indices3.select('NDRE');

var ndmi1 = indices1.select('NDMI');
var ndmi2 = indices2.select('NDMI');
var ndmi3 = indices3.select('NDMI');

var savi1 = indices1.select('SAVI');
var savi2 = indices2.select('SAVI');
var savi3 = indices3.select('SAVI');


// =============================================================
// STEP 7: DISPLAY VEGETATION INDICES
// =============================================================

var ndviPalette = [
  '8c510a',
  'd8b365',
  'f6e8c3',
  'a6d96a',
  '1a9850'
];

var ndviVis = {
  min: 0,
  max: 1,
  palette: ndviPalette
};

// NDVI maps
Map.addLayer(
  ndvi1,
  ndviVis,
  'NDVI March-May',
  true
);

Map.addLayer(
  ndvi2,
  ndviVis,
  'NDVI June-August',
  false
);

Map.addLayer(
  ndvi3,
  ndviVis,
  'NDVI September-November',
  false
);

// Other indices for Period 1
Map.addLayer(
  evi1,
  {min: 0, max: 1, palette: ndviPalette},
  'EVI March-May',
  false
);

Map.addLayer(
  ndre1,
  {min: 0, max: 1, palette: ndviPalette},
  'NDRE March-May',
  false
);

Map.addLayer(
  ndmi1,
  {min: -0.5, max: 0.5, palette: [
    'a6611a', 'f5f5f5', '018571'
  ]},
  'NDMI March-May',
  false
);

Map.addLayer(
  savi1,
  {min: 0, max: 1, palette: ndviPalette},
  'SAVI March-May',
  false
);


// =============================================================
// STEP 8: CALCULATE MEAN NDVI FOR EACH PERIOD
// =============================================================

function calculateMeanNDVI(image, periodName) {

  var mean = image.reduceRegion({
    reducer: ee.Reducer.mean(),
    geometry: studyArea,
    scale: 20,
    maxPixels: 1e13,
    tileScale: 4
  });

  print(
    'MEAN NDVI - ' + periodName,
    mean
  );
}

calculateMeanNDVI(ndvi1, 'March-May 2025');

calculateMeanNDVI(ndvi2, 'June-August 2025');

calculateMeanNDVI(ndvi3, 'September-November 2025');


// =============================================================
// STEP 9: CLASSIFY NDVI INTO FIVE GREENNESS CATEGORIES
// =============================================================

// Classification thresholds:
// 1 = Below 0.20
// 2 = 0.20 to below 0.40
// 3 = 0.40 to below 0.60
// 4 = 0.60 to below 0.80
// 5 = 0.80 and above

function classifyNDVI(image) {

  var classified = image.expression(
    "(b('NDVI') < 0.20) ? 1" +
    ": (b('NDVI') < 0.40) ? 2" +
    ": (b('NDVI') < 0.60) ? 3" +
    ": (b('NDVI') < 0.80) ? 4" +
    ": 5"
  ).rename('Greenness_Class').toInt();

  return classified;
}

var ndviClass1 = classifyNDVI(ndvi1);
var ndviClass2 = classifyNDVI(ndvi2);
var ndviClass3 = classifyNDVI(ndvi3);


// Greenness colour palette
var greennessPalette = [
  '8c510a',
  'd8b365',
  'ffffbf',
  'a6d96a',
  '1a9850'
];

// Display classified maps
Map.addLayer(
  ndviClass1,
  {min: 1, max: 5, palette: greennessPalette},
  'Greenness March-May',
  false
);

Map.addLayer(
  ndviClass2,
  {min: 1, max: 5, palette: greennessPalette},
  'Greenness June-August',
  false
);

Map.addLayer(
  ndviClass3,
  {min: 1, max: 5, palette: greennessPalette},
  'Greenness September-November',
  false
);


// =============================================================
// STEP 10: CALCULATE NDVI GREENNESS AREA STATISTICS
// =============================================================

function calculateAreaStats(classifiedImage, periodName) {

  var areaImage = ee.Image.pixelArea()
    .divide(10000)
    .rename('Area_ha')
    .addBands(
      classifiedImage.rename('Class')
    );

  var groupedStats = areaImage.reduceRegion({
    reducer: ee.Reducer.sum().group({
      groupField: 1,
      groupName: 'Class'
    }),
    geometry: studyArea,
    scale: 20,
    maxPixels: 1e13,
    tileScale: 4
  });

  var groups = ee.List(
    groupedStats.get('groups')
  );

  var totalArea = ee.Number(
    groups.iterate(function(item, sum) {

      var dictionary = ee.Dictionary(item);

      return ee.Number(sum).add(
        ee.Number(dictionary.get('sum'))
      );

    }, 0)
  );

  var results = ee.FeatureCollection(
    groups.map(function(item) {

      var dictionary = ee.Dictionary(item);

      var classID = ee.Number(
        dictionary.get('Class')
      );

      var areaHa = ee.Number(
        dictionary.get('sum')
      );

      var percentage = areaHa
        .divide(totalArea)
        .multiply(100);

      var category = ee.String(
        ee.Algorithms.If(
          classID.eq(1), 'Very low greenness',
          ee.Algorithms.If(
            classID.eq(2), 'Low greenness',
            ee.Algorithms.If(
              classID.eq(3), 'Moderate greenness',
              ee.Algorithms.If(
                classID.eq(4), 'High greenness',
                'Very high greenness'
              )
            )
          )
        )
      );

      return ee.Feature(null, {
        Period: periodName,
        Class_ID: classID,
        Category: category,
        Area_ha: areaHa,
        Percentage: percentage
      });

    })
  );

  return results;
}


// Calculate area statistics
var areaStats1 = calculateAreaStats(
  ndviClass1,
  'March-May 2025'
);

var areaStats2 = calculateAreaStats(
  ndviClass2,
  'June-August 2025'
);

var areaStats3 = calculateAreaStats(
  ndviClass3,
  'September-November 2025'
);


// Combine area statistics
var allAreaStats = areaStats1
  .merge(areaStats2)
  .merge(areaStats3);


// Print results
print('NDVI AREA STATISTICS - ALL PERIODS', allAreaStats);

print('AREA STATISTICS - MARCH TO MAY', areaStats1);

print('AREA STATISTICS - JUNE TO AUGUST', areaStats2);

print('AREA STATISTICS - SEPTEMBER TO NOVEMBER', areaStats3);

print('TOTAL VALID AREA - MARCH TO MAY (ha)',
  areaStats1.aggregate_sum('Area_ha'));

print('TOTAL VALID AREA - JUNE TO AUGUST (ha)',
  areaStats2.aggregate_sum('Area_ha'));

print('TOTAL VALID AREA - SEPTEMBER TO NOVEMBER (ha)',
  areaStats3.aggregate_sum('Area_ha'));


// =============================================================
// STEP 11: SEASONAL NDVI CHANGE DETECTION
// =============================================================

// Comparison 1: March-May to June-August
var change1 = ndvi2.subtract(ndvi1)
  .rename('NDVI_Change');

// Comparison 2: June-August to September-November
var change2 = ndvi3.subtract(ndvi2)
  .rename('NDVI_Change');

// Comparison 3: March-May to September-November
var change3 = ndvi3.subtract(ndvi1)
  .rename('NDVI_Change');


// Continuous change visualization
var changePalette = [
  'a50026',
  'd73027',
  'fdae61',
  'ffffbf',
  'a6d96a',
  '66bd63',
  '1a9850'
];

var changeVis = {
  min: -0.30,
  max: 0.30,
  palette: changePalette
};

// Display continuous change maps
Map.addLayer(
  change1,
  changeVis,
  'NDVI Change March-June',
  false
);

Map.addLayer(
  change2,
  changeVis,
  'NDVI Change June-September',
  false
);

Map.addLayer(
  change3,
  changeVis,
  'NDVI Change Overall 2025',
  false
);


// Print mean NDVI change
print(
  'Mean NDVI Change: March-May to June-August',
  change1.reduceRegion({
    reducer: ee.Reducer.mean(),
    geometry: studyArea,
    scale: 20,
    maxPixels: 1e13,
    tileScale: 4
  })
);

print(
  'Mean NDVI Change: June-August to September-November',
  change2.reduceRegion({
    reducer: ee.Reducer.mean(),
    geometry: studyArea,
    scale: 20,
    maxPixels: 1e13,
    tileScale: 4
  })
);

print(
  'Mean NDVI Change: March-May to September-November',
  change3.reduceRegion({
    reducer: ee.Reducer.mean(),
    geometry: studyArea,
    scale: 20,
    maxPixels: 1e13,
    tileScale: 4
  })
);


// =============================================================
// STEP 12: CLASSIFY NDVI CHANGE
// =============================================================

// 1 = Decreased greenness
// 2 = Stable greenness
// 3 = Increased greenness

function classifyChange(image) {

  return image.expression(
    "(b('NDVI_Change') < -0.05) ? 1" +
    ": (b('NDVI_Change') <= 0.05) ? 2" +
    ": 3"
  ).rename('Change_Class').toInt();
}

var changeClass1 = classifyChange(change1);
var changeClass2 = classifyChange(change2);
var changeClass3 = classifyChange(change3);


// Change classification palette
var changeClassPalette = [
  'd73027',  // Decreased
  'ffffbf',  // Stable
  '1a9850'   // Increased
];

// Display classified change maps
// Keep these hidden initially to reduce map rendering load.

Map.addLayer(
  changeClass1,
  {min: 1, max: 3, palette: changeClassPalette},
  'Classified Change March-June',
  false
);

Map.addLayer(
  changeClass2,
  {min: 1, max: 3, palette: changeClassPalette},
  'Classified Change June-September',
  false
);

Map.addLayer(
  changeClass3,
  {min: 1, max: 3, palette: changeClassPalette},
  'Classified Overall Change 2025',
  true
);


// =============================================================
// STEP 13: CALCULATE NDVI CHANGE AREA STATISTICS
// =============================================================

function calculateChangeArea(classifiedImage, comparisonName) {

  var changeImage = classifiedImage
    .rename('Change_Class')
    .clip(studyArea);

  var areaImage = ee.Image.pixelArea()
    .divide(10000)
    .rename('Area_ha')
    .addBands(changeImage);

  var groupedStats = areaImage.reduceRegion({
    reducer: ee.Reducer.sum().group({
      groupField: 1,
      groupName: 'Change_Class'
    }),
    geometry: studyArea,
    scale: 20,
    maxPixels: 1e13,
    tileScale: 4
  });

  var groups = ee.List(
    groupedStats.get('groups')
  );

  var totalArea = ee.Number(
    groups.iterate(function(item, sum) {

      var dictionary = ee.Dictionary(item);

      return ee.Number(sum).add(
        ee.Number(dictionary.get('sum'))
      );

    }, 0)
  );

  var results = ee.FeatureCollection(
    groups.map(function(item) {

      var dictionary = ee.Dictionary(item);

      var classID = ee.Number(
        dictionary.get('Change_Class')
      );

      var areaHa = ee.Number(
        dictionary.get('sum')
      );

      var percentage = areaHa
        .divide(totalArea)
        .multiply(100);

      var category = ee.String(
        ee.Algorithms.If(
          classID.eq(1),
          'Decreased greenness',
          ee.Algorithms.If(
            classID.eq(2),
            'Stable greenness',
            'Increased greenness'
          )
        )
      );

      return ee.Feature(null, {
        Comparison: comparisonName,
        Change_Class: classID,
        Category: category,
        Area_ha: areaHa,
        Percentage: percentage
      });

    })
  );

  return results;
}


// Calculate area statistics for all comparisons

var changeArea1 = calculateChangeArea(
  changeClass1,
  'March-May to June-August'
);

var changeArea2 = calculateChangeArea(
  changeClass2,
  'June-August to September-November'
);

var changeArea3 = calculateChangeArea(
  changeClass3,
  'March-May to September-November'
);


// Combine results
var allChangeAreaStats = changeArea1
  .merge(changeArea2)
  .merge(changeArea3);


// Print results
print(
  'NDVI CHANGE AREA STATISTICS - ALL PERIODS',
  allChangeAreaStats
);

print(
  'CHANGE AREA - MARCH TO JUNE',
  changeArea1
);

print(
  'CHANGE AREA - JUNE TO SEPTEMBER',
  changeArea2
);

print(
  'CHANGE AREA - OVERALL 2025',
  changeArea3
);


// Print total areas
print(
  'TOTAL VALID CHANGE AREA - COMPARISON 1 (ha)',
  changeArea1.aggregate_sum('Area_ha')
);

print(
  'TOTAL VALID CHANGE AREA - COMPARISON 2 (ha)',
  changeArea2.aggregate_sum('Area_ha')
);

print(
  'TOTAL VALID CHANGE AREA - OVERALL 2025 (ha)',
  changeArea3.aggregate_sum('Area_ha')
);


// Print actual category names, areas and percentages
print(
  'OVERALL CHANGE - CATEGORY NAMES',
  changeArea3.aggregate_array('Category')
);

print(
  'OVERALL CHANGE - AREA IN HECTARES',
  changeArea3.aggregate_array('Area_ha')
);

print(
  'OVERALL CHANGE - PERCENTAGES',
  changeArea3.aggregate_array('Percentage')
);


// =============================================================
// STEP 14: EXPORT VEGETATION MAPS TO GOOGLE DRIVE
// =============================================================

// All maps exported at 20-metre scale.
// The exports are analytical GeoTIFF rasters.

// MAP 1: NDVI MARCH-MAY
Export.image.toDrive({
  image: ndvi1.clip(studyArea).toFloat(),
  description: 'Kakamega_NDVI_March_May_2025',
  folder: 'Kakamega_Vegetation_Study',
  fileNamePrefix: 'NDVI_March_May_2025',
  region: studyArea,
  scale: 20,
  maxPixels: 1e13,
  fileFormat: 'GeoTIFF'
});


// MAP 2: NDVI JUNE-AUGUST
Export.image.toDrive({
  image: ndvi2.clip(studyArea).toFloat(),
  description: 'Kakamega_NDVI_June_August_2025',
  folder: 'Kakamega_Vegetation_Study',
  fileNamePrefix: 'NDVI_June_August_2025',
  region: studyArea,
  scale: 20,
  maxPixels: 1e13,
  fileFormat: 'GeoTIFF'
});


// MAP 3: NDVI SEPTEMBER-NOVEMBER
Export.image.toDrive({
  image: ndvi3.clip(studyArea).toFloat(),
  description: 'Kakamega_NDVI_September_November_2025',
  folder: 'Kakamega_Vegetation_Study',
  fileNamePrefix: 'NDVI_September_November_2025',
  region: studyArea,
  scale: 20,
  maxPixels: 1e13,
  fileFormat: 'GeoTIFF'
});


// MAP 4: OVERALL CONTINUOUS NDVI CHANGE
Export.image.toDrive({
  image: change3.clip(studyArea).toFloat(),
  description: 'Kakamega_Overall_NDVI_Change_2025',
  folder: 'Kakamega_Vegetation_Study',
  fileNamePrefix: 'Overall_NDVI_Change_2025',
  region: studyArea,
  scale: 20,
  maxPixels: 1e13,
  fileFormat: 'GeoTIFF'
});


// MAP 5: OVERALL CLASSIFIED VEGETATION CHANGE
Export.image.toDrive({
  image: changeClass3.clip(studyArea).toInt8(),
  description: 'Kakamega_Classified_Vegetation_Change_2025',
  folder: 'Kakamega_Vegetation_Study',
  fileNamePrefix: 'Classified_Vegetation_Change_2025',
  region: studyArea,
  scale: 20,
  maxPixels: 1e13,
  fileFormat: 'GeoTIFF'
});


// =============================================================
// STEP 15: EXPORT STATISTICAL TABLES TO GOOGLE DRIVE
// =============================================================

// Export seasonal NDVI area statistics
Export.table.toDrive({
  collection: allAreaStats,
  description: 'Kakamega_NDVI_Area_Statistics_2025',
  folder: 'Kakamega_Vegetation_Study',
  fileNamePrefix: 'NDVI_Area_Statistics_2025',
  fileFormat: 'CSV'
});


// Export NDVI change area statistics
Export.table.toDrive({
  collection: allChangeAreaStats,
  description: 'Kakamega_NDVI_Change_Area_Statistics_2025',
  folder: 'Kakamega_Vegetation_Study',
  fileNamePrefix: 'NDVI_Change_Area_Statistics_2025',
  fileFormat: 'CSV'
});

print('KAKAMEGA SEASONAL VEGETATION DYNAMICS ANALYSIS COMPLETED');

print('EXPORT TASKS HAVE BEEN CREATED. OPEN THE TASKS TAB TO RUN THEM.');
