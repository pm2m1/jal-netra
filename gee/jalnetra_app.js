/*  Jalnetra · Earth Engine app
 *  Any area (up to 30 × 30 km), any monsoon since 2017: tank fill and flood signs from Sentinel-1 radar,
 *  computed in Google's cloud. Nothing is downloaded to the user's phone or laptop.
 *  English · తెలుగు · हिंदी
 *
 *  How to use: paste this whole file into https://code.earthengine.google.com, press Run,
 *  then Apps → New App to publish it. See gee/README.md.
 *
 *  Method (same idea as the Python pipeline, adapted to Earth Engine):
 *   1. Sentinel-1 GRD (IW, VV+VH) passes over the area; the orbit track with the most full-cover passes is used.
 *   2. Per pass: speckle smoothing (30 m mean in linear power), Otsu threshold on VV in dB, clamped to [-24, -14].
 *   3. Water is only allowed where the terrain can hold it: height above nearest drainage < 15 m, slope < 8°
 *      (MERIT Hydro, SRTM), or where JRC Global Surface Water saw water > 50 % of the time.
 *   4. Water bodies = places wet on ≥ 25 % of passes, or inside JRC's maximum water extent (≥ 2 ha).
 *      Fill = water seen ÷ that full extent.
 *   5. Flood signs = new water vs the driest pass, outside known water; water on cropland (ESA WorldCover)
 *      is shown separately (often paddy).
 *   Optional: the owner's EOS-04 (ISRO) water masks for areas uploaded as an asset (see gee-pack).
 */

// ============================== SETTINGS (edit these) ==============================
var EOS04_ASSET = '';   // e.g. 'projects/YOUR-PROJECT/assets/jalnetra/eos04_water'  (from `jalnetra gee-pack`)
var EOS04_DATES = [];   // paste the line printed by `jalnetra gee-pack`, e.g. ['2025-06-13', '2025-06-30', ...]
var NAMES_ASSET = '';   // e.g. 'projects/YOUR-PROJECT/assets/jalnetra/water_bodies'  (names in en / te / hi)
var SITE_URL = 'https://pm2m1.github.io/jal-netra/';
var REPO_URL = 'https://github.com/pm2m1/jal-netra';
var MAX_SIDE_KM = 30;
var SCALE = 20;          // metres: analysis pixel size
var DEMO_AOI = ee.Geometry.Rectangle([79.48, 17.93, 79.68, 18.07]);   // Warangal – Hanamkonda
// ===================================================================================

var S1 = ee.ImageCollection('COPERNICUS/S1_GRD');
var GSW = ee.Image('JRC/GSW1_4/GlobalSurfaceWater');
var OCC = GSW.select('occurrence').unmask(0);
var MAXEXT = GSW.select('max_extent').unmask(0);
var HAND = ee.Image('MERIT/Hydro/v1_0_1').select('hnd').unmask(999);
var SLOPE = ee.Terrain.slope(ee.Image('USGS/SRTMGL1_003')).unmask(90);
var WC = ee.ImageCollection('ESA/WorldCover/v200').first().select('Map');
var OK_LAND = HAND.lt(15).and(SLOPE.lt(8)).or(OCC.gt(50));

var COL = {full: '1d4ed8', mostly: '3b82f6', half: 'f59e0b', low: 'ea580c', dry: '92400e', nodata: '94a3b8'};
var STATUS = ['full', 'mostly', 'half', 'low', 'dry', 'nodata'];
var ACRE = 2.4711;

// ============================== TEXT ==============================
var T = {
  en: {
    title: 'Jalnetra', sub: 'How full are the tanks? Any area, from satellite radar, through cloud.',
    lang: 'Language', step1: '1. Choose an area (up to 30 × 30 km)', draw: '✏️ Draw a rectangle', demo: 'Warangal demo',
    step2: '2. Choose the season', year: 'Monsoon of', from: 'From (YYYY-MM-DD)', to: 'To',
    step3: '3. Run', run: '▶ Analyse this area', busy: 'Working… Google’s computers are reading the radar passes. This takes 1–3 minutes.',
    need_area: 'First draw an area on the map (or press “Warangal demo”).',
    too_big: 'Area is too big ({w} × {h} km). Please keep each side under {max} km.',
    no_passes: 'No full radar passes found for this area and dates. Try a longer period.',
    no_water: 'No water bodies found in this area.',
    found: '{n} radar passes ({t}), {k} water bodies.', sensor_eos: 'Also using {n} EOS-04 (ISRO) passes for this area.',
    date: 'Show date', total: 'Water in the whole area (hectares)', bodies: 'Water bodies (largest first) · click one',
    st_full: 'Full', st_mostly: 'Mostly full (about ¾)', st_half: 'About half full', st_low: 'Low (about ¼)', st_dry: 'Nearly dry', st_nodata: 'Not seen',
    body: 'Water body {id}', area: 'Full extent: {ha} ha ({ac} acres)', on: 'On {d}: {p}% full — about {ac} acres of water.',
    trend_up: '▲ Filling up', trend_down: '▼ Going down', trend_flat: '● About the same', trend_na: 'Not enough passes', was: '(was {p}% on {d})',
    sure_good: 'How sure: good', sure_fair: 'How sure: fair — part of it was not seen on this date',
    fill_chart: 'Fill (%) through the season', floods: 'Flood signs on {d}: {f} ha possible flooding, {c} ha water on cropland (paddy?).',
    download: '⬇ Download all numbers (CSV)', dl_ready: 'Download ready: click here', site: 'Project website', code: 'Open-source code',
    click_hint: 'Tip: click any water body on the map.', nothing_here: 'No water body here.',
    lg_water: 'water on this date', lg_flood: 'possible flooding', lg_crop: 'water on cropland', lg_freq: 'how often wet',
    disclaim: 'Satellite estimate, not an official figure. Radar sees water area, not depth. Weeds or very rough water can hide water. Check locally before decisions.',
    credits: 'Data: Copernicus Sentinel-1 (ESA), JRC Global Surface Water, MERIT Hydro, SRTM, ESA WorldCover; EOS-04 © NRSC/ISRO where shown. Computed on Google Earth Engine.'
  },
  te: {
    title: 'జలనేత్ర', sub: 'చెరువులు ఎంత నిండాయి? ఏ ప్రాంతమైనా, మేఘాల గుండా ఉపగ్రహ రాడార్‌తో.',
    lang: 'భాష', step1: '1. ప్రాంతాన్ని ఎంచుకోండి (30 × 30 కి.మీ. వరకు)', draw: '✏️ దీర్ఘచతురస్రం గీయండి', demo: 'వరంగల్ ఉదాహరణ',
    step2: '2. సీజన్ ఎంచుకోండి', year: 'వర్షాకాలం సంవత్సరం', from: 'నుండి (YYYY-MM-DD)', to: 'వరకు',
    step3: '3. ప్రారంభించండి', run: '▶ ఈ ప్రాంతాన్ని విశ్లేషించండి', busy: 'పని జరుగుతోంది… గూగుల్ కంప్యూటర్లు రాడార్ చిత్రాలను చదువుతున్నాయి. 1–3 నిమిషాలు పడుతుంది.',
    need_area: 'ముందుగా మ్యాప్‌పై ప్రాంతాన్ని గీయండి (లేదా “వరంగల్ ఉదాహరణ” నొక్కండి).',
    too_big: 'ప్రాంతం చాలా పెద్దది ({w} × {h} కి.మీ.). ప్రతి వైపు {max} కి.మీ. లోపు ఉంచండి.',
    no_passes: 'ఈ ప్రాంతం, తేదీలకు పూర్తి రాడార్ చిత్రాలు దొరకలేదు. ఎక్కువ కాలం ఎంచుకోండి.',
    no_water: 'ఈ ప్రాంతంలో నీటి వనరులు కనిపించలేదు.',
    found: '{n} రాడార్ చిత్రాలు ({t}), {k} నీటి వనరులు.', sensor_eos: 'ఈ ప్రాంతానికి {n} EOS-04 (ఇస్రో) చిత్రాలు కూడా వాడుతున్నాం.',
    date: 'తేదీ చూపించు', total: 'మొత్తం ప్రాంతంలో నీరు (హెక్టార్లు)', bodies: 'నీటి వనరులు (పెద్దవి ముందు) · ఒకదాన్ని నొక్కండి',
    st_full: 'నిండుగా ఉంది', st_mostly: 'దాదాపు నిండింది (సుమారు ముప్పావు)', st_half: 'సుమారు సగం నిండింది', st_low: 'తక్కువ నీరు (సుమారు పావు)', st_dry: 'దాదాపు ఎండిపోయింది', st_nodata: 'కనిపించలేదు',
    body: 'నీటి వనరు {id}', area: 'పూర్తి విస్తీర్ణం: {ha} హెక్టార్లు ({ac} ఎకరాలు)', on: '{d} నాటికి: {p}% నిండింది — సుమారు {ac} ఎకరాల నీరు.',
    trend_up: '▲ నిండుతోంది', trend_down: '▼ తగ్గుతోంది', trend_flat: '● దాదాపు అలాగే ఉంది', trend_na: 'తగినన్ని చిత్రాలు లేవు', was: '({d} న {p}% ఉండేది)',
    sure_good: 'నమ్మకం: బాగుంది', sure_fair: 'నమ్మకం: పర్వాలేదు — ఈ తేదీన కొంత భాగం కనిపించలేదు',
    fill_chart: 'సీజన్ అంతా నిండిన శాతం', floods: '{d} న వరద సూచనలు: {f} హెక్టార్లు వరద అవకాశం, {c} హెక్టార్లు పొలాల్లో నీరు (వరి?).',
    download: '⬇ అన్ని సంఖ్యలు డౌన్‌లోడ్ (CSV)', dl_ready: 'డౌన్‌లోడ్ సిద్ధం: ఇక్కడ నొక్కండి', site: 'ప్రాజెక్టు వెబ్‌సైట్', code: 'ఓపెన్-సోర్స్ కోడ్',
    click_hint: 'సూచన: మ్యాప్‌పై ఏ నీటి వనరునైనా నొక్కండి.', nothing_here: 'ఇక్కడ నీటి వనరు లేదు.',
    lg_water: 'ఈ తేదీన నీరు', lg_flood: 'వరద అవకాశం', lg_crop: 'పొలాల్లో నీరు', lg_freq: 'ఎంత తరచుగా నీరు',
    disclaim: 'ఇది ఉపగ్రహ అంచనా, అధికారిక సంఖ్య కాదు. రాడార్ నీటి విస్తీర్ణం చూస్తుంది, లోతు కాదు. కలుపు లేదా అలజడి నీరు నీటిని దాచవచ్చు. నిర్ణయాలకు ముందు స్థానికంగా సరిచూడండి.',
    credits: 'డేటా: కోపర్నికస్ సెంటినెల్-1 (ESA), JRC Global Surface Water, MERIT Hydro, SRTM, ESA WorldCover; చూపిన చోట EOS-04 © NRSC/ఇస్రో. గూగుల్ ఎర్త్ ఇంజిన్‌పై లెక్కించబడింది.'
  },
  hi: {
    title: 'जलनेत्र', sub: 'तालाब कितने भरे हैं? कोई भी इलाका, बादलों के पार उपग्रह रडार से।',
    lang: 'भाषा', step1: '1. इलाका चुनें (30 × 30 कि.मी. तक)', draw: '✏️ आयत बनाएँ', demo: 'वारंगल उदाहरण',
    step2: '2. मौसम चुनें', year: 'मानसून का साल', from: 'से (YYYY-MM-DD)', to: 'तक',
    step3: '3. चलाएँ', run: '▶ इस इलाके का विश्लेषण करें', busy: 'काम चल रहा है… गूगल के कंप्यूटर रडार तस्वीरें पढ़ रहे हैं। 1–3 मिनट लगेंगे।',
    need_area: 'पहले नक्शे पर इलाका बनाएँ (या “वारंगल उदाहरण” दबाएँ)।',
    too_big: 'इलाका बहुत बड़ा है ({w} × {h} कि.मी.)। हर तरफ़ {max} कि.मी. से कम रखें।',
    no_passes: 'इस इलाके और तारीखों के लिए पूरी रडार तस्वीरें नहीं मिलीं। लंबी अवधि चुनें।',
    no_water: 'इस इलाके में कोई जलाशय नहीं मिला।',
    found: '{n} रडार तस्वीरें ({t}), {k} जलाशय।', sensor_eos: 'इस इलाके के लिए {n} EOS-04 (इसरो) तस्वीरें भी इस्तेमाल हो रही हैं।',
    date: 'तारीख दिखाएँ', total: 'पूरे इलाके में पानी (हेक्टेयर)', bodies: 'जलाशय (बड़े पहले) · किसी पर क्लिक करें',
    st_full: 'भरा हुआ', st_mostly: 'ज़्यादातर भरा (लगभग ¾)', st_half: 'लगभग आधा भरा', st_low: 'कम पानी (लगभग ¼)', st_dry: 'लगभग सूखा', st_nodata: 'नहीं दिखा',
    body: 'जलाशय {id}', area: 'पूरा क्षेत्र: {ha} हेक्टेयर ({ac} एकड़)', on: '{d} को: {p}% भरा — लगभग {ac} एकड़ पानी।',
    trend_up: '▲ भर रहा है', trend_down: '▼ घट रहा है', trend_flat: '● लगभग वैसा ही', trend_na: 'पर्याप्त तस्वीरें नहीं', was: '({d} को {p}% था)',
    sure_good: 'भरोसा: अच्छा', sure_fair: 'भरोसा: ठीक-ठाक — इस तारीख को कुछ हिस्सा नहीं दिखा',
    fill_chart: 'पूरे मौसम में भराव (%)', floods: '{d} को बाढ़ के संकेत: {f} हेक्टेयर संभावित बाढ़, {c} हेक्टेयर खेतों में पानी (धान?)।',
    download: '⬇ सारे आँकड़े डाउनलोड करें (CSV)', dl_ready: 'डाउनलोड तैयार: यहाँ क्लिक करें', site: 'प्रोजेक्ट वेबसाइट', code: 'ओपन-सोर्स कोड',
    click_hint: 'सुझाव: नक्शे पर किसी भी जलाशय पर क्लिक करें।', nothing_here: 'यहाँ कोई जलाशय नहीं।',
    lg_water: 'इस तारीख का पानी', lg_flood: 'संभावित बाढ़', lg_crop: 'खेतों में पानी', lg_freq: 'कितनी बार पानी',
    disclaim: 'यह उपग्रह से अनुमान है, आधिकारिक आँकड़ा नहीं। रडार पानी का क्षेत्र देखता है, गहराई नहीं। खरपतवार या लहरदार पानी पानी को छिपा सकता है। फ़ैसले से पहले स्थानीय रूप से जाँच लें।',
    credits: 'डेटा: कोपरनिकस सेंटिनल-1 (ESA), JRC Global Surface Water, MERIT Hydro, SRTM, ESA WorldCover; जहाँ दिखाया गया वहाँ EOS-04 © NRSC/इसरो। गूगल अर्थ इंजन पर गणना।'
  }
};
var lang = 'en';
function t(k, v) {
  var s = (T[lang][k] !== undefined) ? T[lang][k] : (T.en[k] !== undefined ? T.en[k] : k);
  if (v) { for (var a in v) { s = s.split('{' + a + '}').join(String(v[a])); } }
  return s;
}

// ============================== ANALYSIS (server side) ==============================
function otsu(histogram) {
  var h = ee.Dictionary(histogram);
  var counts = ee.Array(h.get('histogram'));
  var means = ee.Array(h.get('bucketMeans'));
  var size = means.length().get([0]);
  var total = counts.reduce(ee.Reducer.sum(), [0]).get([0]);
  var sum = means.multiply(counts).reduce(ee.Reducer.sum(), [0]).get([0]);
  var mean = sum.divide(total);
  var bss = ee.List.sequence(1, ee.Number(size).subtract(1)).map(function (i) {
    var aCounts = counts.slice(0, 0, i);
    var aCount = aCounts.reduce(ee.Reducer.sum(), [0]).get([0]);
    var aMean = means.slice(0, 0, i).multiply(aCounts).reduce(ee.Reducer.sum(), [0]).get([0]).divide(aCount.max(1));
    var bCount = total.subtract(aCount);
    var bMean = sum.subtract(aCount.multiply(aMean)).divide(bCount.max(1));
    return aCount.multiply(aMean.subtract(mean).pow(2)).add(bCount.multiply(bMean.subtract(mean).pow(2)));
  });
  return means.slice(0, 1).sort(ee.Array(bss)).get([-1]);
}

function s1Collection(aoi, start, end) {
  return S1.filterBounds(aoi).filterDate(start, end)
    .filter(ee.Filter.eq('instrumentMode', 'IW'))
    .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VV'))
    .filter(ee.Filter.listContains('transmitterReceiverPolarisation', 'VH'))
    .map(function (im) {
      var track = ee.String(im.get('orbitProperties_pass')).slice(0, 3).cat('-')
        .cat(ee.Number(im.get('relativeOrbitNumber_start')).toInt().format('%d'));
      return im.set({track: track, day: im.date().format('YYYY-MM-dd')});
    });
}

function dailyMosaics(c, aoi) {
  var keys = c.aggregate_array('track').zip(c.aggregate_array('day')).map(function (p) {
    p = ee.List(p);
    return ee.String(p.get(0)).cat('_').cat(ee.String(p.get(1)));
  }).distinct();
  return ee.ImageCollection.fromImages(keys.map(function (k) {
    var parts = ee.String(k).split('_');
    var track = parts.get(0), day = parts.get(1);
    var m = c.filter(ee.Filter.eq('track', track)).filter(ee.Filter.eq('day', day))
      .mosaic().select(['VV', 'VH']).clip(aoi);
    var cover = m.select('VV').mask().reduceRegion({reducer: ee.Reducer.mean(), geometry: aoi, scale: 200, maxPixels: 1e9}).get('VV');
    return m.set({track: track, day: day, cover: cover, 'system:time_start': ee.Date(day).millis()});
  }));
}

function waterOf(img, aoi) {
  var lin = ee.Image(10).pow(img.select('VV').divide(10));
  var vv = lin.focalMean(30, 'circle', 'meters').log10().multiply(10).rename('VV');
  var h = vv.reduceRegion({reducer: ee.Reducer.histogram(200, 0.1), geometry: aoi, scale: 40, maxPixels: 1e9, bestEffort: true}).get('VV');
  var thr = ee.Number(ee.Algorithms.If(h, otsu(h), -18)).max(-24).min(-14);
  var water = vv.lt(thr).and(OK_LAND).rename('water').updateMask(img.select('VV').mask());
  return water.set({thr: thr, day: img.get('day'), sensor: 'S1', 'system:time_start': img.get('system:time_start')});
}

function eosWaters(aoi) {
  var e = ee.Image(EOS04_ASSET);
  return ee.ImageCollection(EOS04_DATES.map(function (d, i) {
    var b = e.select('b' + (i + 1));
    return b.eq(1).rename('water').updateMask(b.neq(255)).clip(aoi)
      .set({day: d, sensor: 'EOS04', 'system:time_start': ee.Date(d).millis()});
  }));
}

function areaOf(mask, aoi, scale) {
  return ee.Image.pixelArea().updateMask(mask).reduceRegion({reducer: ee.Reducer.sum(), geometry: aoi, scale: scale || 40, maxPixels: 1e10, bestEffort: true}).values().get(0);
}

function analyse(aoi, days, track) {
  var daily = dailyMosaics(s1Collection(aoi, days[0], ee.Date(days[days.length - 1]).advance(1, 'day')), aoi)
    .filter(ee.Filter.eq('track', track)).filter(ee.Filter.inList('day', days)).sort('system:time_start');
  var waters = daily.map(function (im) { return waterOf(im, aoi); });
  var freq = waters.map(function (w) { return w.unmask(0).updateMask(w.mask()); }).mean().unmask(0).clip(aoi);
  var bed0 = freq.gte(0.25).or(MAXEXT.eq(1)).and(OK_LAND).selfMask().clip(aoi);
  var bed = bed0.updateMask(bed0.connectedPixelCount(100, true).gte(40));   // drop specks < ~1.6 ha before vectorising
  var vec = bed.reduceToVectors({geometry: aoi, scale: SCALE, geometryType: 'polygon', eightConnected: true,
                                 maxPixels: 1e10, bestEffort: true, labelProperty: 'one'})
    .map(function (f) { return f.set('area_m2', f.geometry().area(5)); })
    .filter(ee.Filter.gte('area_m2', 20000)).sort('area_m2', false).limit(250);
  var lst = vec.toList(250);
  var numbered = ee.List.sequence(0, lst.size().subtract(1).max(0)).map(function (i) {
    var f = ee.Feature(lst.get(i));
    var c = f.geometry().centroid(10).coordinates();
    return ee.Feature(f.geometry(), {wid: ee.Number(i).add(1).toInt().format('W%03d'), lon: c.get(0), lat: c.get(1),
                                     area_m2: f.get('area_m2')});
  });
  var objs = ee.FeatureCollection(ee.List(ee.Algorithms.If(lst.size().gt(0), numbered, ee.List([]))));
  if (NAMES_ASSET) {
    var named = ee.FeatureCollection(NAMES_ASSET);
    objs = ee.Join.saveFirst({matchKey: 'nm', outer: true})
      .apply(objs, named, ee.Filter.intersects({leftField: '.geo', rightField: '.geo', maxError: 10}))
      .map(function (f) {
        var nm = ee.Feature(ee.Algorithms.If(f.get('nm'), f.get('nm'), ee.Feature(null, {})));
        var g = function (k) { return ee.Algorithms.If(nm.get(k), nm.get(k), ''); };
        return ee.Feature(f.geometry(), {wid: f.get('wid'), lon: f.get('lon'), lat: f.get('lat'), area_m2: f.get('area_m2'),
                                         name_en: g('name_en'), name_te: g('name_te'), name_hi: g('name_hi')});
      });
  }
  var withTot = waters.map(function (w) { return w.set('tot', areaOf(w.eq(1), aoi)); });
  var ref = ee.Image(withTot.sort('tot').first());
  var known = OCC.gte(10).or(bed.unmask(0));
  var dayInfo = withTot.map(function (w) {
    var nw = w.eq(1).and(ref.unmask(0).eq(0)).and(known.not());
    return ee.Feature(null, {day: w.get('day'), thr: w.get('thr'), tot: w.get('tot'),
                             flood: areaOf(nw.and(WC.neq(40)), aoi), crop: areaOf(nw.and(WC.eq(40)), aoi)});
  });
  function statsOf(col) {
    return col.map(function (w) {
      var img = ee.Image.pixelArea().updateMask(w.eq(1)).rename('w')
        .addBands(ee.Image.pixelArea().updateMask(w.mask().gt(0)).rename('v'));
      return img.reduceRegions({collection: objs, reducer: ee.Reducer.sum(), scale: SCALE}).map(function (f) {
        var z = function (k) { return ee.Algorithms.If(f.get(k), f.get(k), 0); };
        return ee.Feature(null, {sensor: w.get('sensor'), wid: f.get('wid'), day: w.get('day'),
                                 water_m2: z('w'), seen_m2: z('v'), full_m2: f.get('area_m2')});
      });
    }).flatten();
  }
  var stats = statsOf(waters);
  return {daily: daily, waters: waters, freq: freq, bed: bed, objs: objs, ref: ref, known: known,
          dayInfo: ee.FeatureCollection(dayInfo), stats: stats, statsOf: statsOf};
}

// ============================== UI ==============================
ui.root.clear();
var map = ui.Map();
map.setOptions('HYBRID');
map.style().set('cursor', 'crosshair');
var panel = ui.Panel({style: {width: '400px', padding: '8px'}});
ui.root.add(ui.SplitPanel({firstPanel: panel, secondPanel: map}));
map.centerObject(DEMO_AOI, 11);

var dt = map.drawingTools();
dt.setShown(false);
dt.setLinked(false);
var aoi = null, R = null, client = null, curDay = 0, selected = null;

var H = {fontSize: '20px', fontWeight: 'bold', margin: '4px 8px 0 8px', color: '#155e75'};
var B = {fontSize: '13px', margin: '2px 8px'};
var S = {fontSize: '14px', fontWeight: 'bold', margin: '10px 8px 2px 8px'};

var langSel = ui.Select({items: [{label: 'English', value: 'en'}, {label: 'తెలుగు', value: 'te'}, {label: 'हिंदी', value: 'hi'}],
                         value: 'en', onChange: function (v) { lang = v; render(); }});
var drawBtn = ui.Button({onClick: function () {
  dt.layers().reset(); dt.setShape('rectangle'); dt.draw();
}});
var demoBtn = ui.Button({onClick: function () { dt.layers().reset(); setAoi(DEMO_AOI); map.centerObject(DEMO_AOI, 11); }});
var thisYear = new Date().getFullYear();
var years = []; for (var y = thisYear; y >= 2017; y--) { years.push(String(y)); }
var defYear = String(new Date().getMonth() >= 5 ? thisYear : thisYear - 1);
var startBox = ui.Textbox({value: defYear + '-06-01', style: {width: '120px'}});
var endBox = ui.Textbox({value: defYear + '-11-30', style: {width: '120px'}});
var yearSel = ui.Select({items: years, value: defYear, onChange: function (v) {
  startBox.setValue(v + '-06-01'); endBox.setValue(v + '-11-30');
}});
var runBtn = ui.Button({style: {stretch: 'horizontal', color: '#0e7490'}, onClick: run});
var status = ui.Label('', {fontSize: '13px', margin: '4px 8px', color: '#0e7490', whiteSpace: 'pre-wrap'});
var results = ui.Panel();
var card = ui.Panel();

dt.onDraw(ui.util.debounce(function (geom) { setAoi(geom); }, 300));

function setAoi(g) {
  dt.setShape(null);
  aoi = ee.Geometry(g).bounds(1);
  map.layers().reset();
  map.addLayer(ee.FeatureCollection([ee.Feature(aoi)]).style({color: 'ffffff', fillColor: '00000000', width: 2}), {}, 'area');
  status.setValue('');
}

function render() {
  panel.clear();
  panel.add(ui.Label(t('title'), H));
  panel.add(ui.Label(t('sub'), B));
  panel.add(ui.Panel([ui.Label(t('lang') + ':', B), langSel], ui.Panel.Layout.flow('horizontal')));
  panel.add(ui.Label(t('step1'), S));
  drawBtn.setLabel(t('draw')); demoBtn.setLabel(t('demo'));
  panel.add(ui.Panel([drawBtn, demoBtn], ui.Panel.Layout.flow('horizontal')));
  panel.add(ui.Label(t('step2'), S));
  panel.add(ui.Panel([ui.Label(t('year'), B), yearSel], ui.Panel.Layout.flow('horizontal')));
  panel.add(ui.Panel([ui.Label(t('from'), B), startBox, ui.Label(t('to'), B), endBox], ui.Panel.Layout.flow('horizontal', true)));
  panel.add(ui.Label(t('step3'), S));
  runBtn.setLabel(t('run'));
  panel.add(runBtn);
  panel.add(status);
  panel.add(results);
  panel.add(card);
  panel.add(ui.Label(t('disclaim'), {fontSize: '11px', color: '#5b6b7f', margin: '12px 8px 2px 8px'}));
  panel.add(ui.Label(t('credits'), {fontSize: '11px', color: '#5b6b7f', margin: '2px 8px'}));
  panel.add(ui.Panel([ui.Label(t('site'), {fontSize: '12px', margin: '2px 8px'}).setUrl(SITE_URL),
                      ui.Label(t('code'), {fontSize: '12px', margin: '2px 8px'}).setUrl(REPO_URL)], ui.Panel.Layout.flow('horizontal')));
  if (client) { showResults(); if (selected) { showCard(selected, true); } }
}

// ------------------------------ helpers (client) ------------------------------
function statusOf(f) {
  if (f === null || f === undefined) { return 'nodata'; }
  return f >= 0.85 ? 'full' : f >= 0.6 ? 'mostly' : f >= 0.35 ? 'half' : f >= 0.1 ? 'low' : 'dry';
}
function fmt(x, d) { return (x === null || x === undefined) ? '–' : Number(x).toFixed(d || 0); }
function fillOf(wid, i, sensor) {
  var r = client.rows[(sensor || 'S1') + '|' + wid + '|' + client.days[i]];
  if (!r || r.seen < 0.5 * r.full) { return null; }
  return Math.min(1, r.water / Math.max(r.seen, 1));
}
function seenFrac(wid, i) {
  var r = client.rows['S1|' + wid + '|' + client.days[i]];
  return r ? r.seen / Math.max(r.full, 1) : 0;
}
function nameOf(o) {
  var n = o['name_' + lang] || o.name_en;
  return n ? n : t('body', {id: o.wid});
}
function lastValid(wid) { for (var i = client.days.length - 1; i >= 0; i--) { if (fillOf(wid, i) !== null) { return i; } } return -1; }
function trendOf(wid, i) {
  if (i < 0) { return null; }
  var ti = Date.parse(client.days[i]), j = -1, k;
  for (k = i - 1; k >= 0; k--) { if (fillOf(wid, k) !== null && ti - Date.parse(client.days[k]) >= 25 * 864e5) { j = k; break; } }
  if (j < 0) { for (k = 0; k < i; k++) { if (fillOf(wid, k) !== null) { j = k; break; } } }
  if (j < 0) { return null; }
  var d = fillOf(wid, i) - fillOf(wid, j);
  return {dir: d > 0.1 ? 'up' : d < -0.1 ? 'down' : 'flat', j: j};
}

// ------------------------------ run ------------------------------
function run() {
  if (!aoi) { status.setValue(t('need_area')); return; }
  results.clear(); card.clear(); client = null; R = null; selected = null;
  status.setValue(t('busy'));
  var start = startBox.getValue(), end = endBox.getValue();
  ee.List([aoi.bounds(1).coordinates()]).evaluate(function (cc, err) {
    if (err) { status.setValue(String(err)); return; }
    var ring = cc[0][0], xs = ring.map(function (p) { return p[0]; }), ys = ring.map(function (p) { return p[1]; });
    var lat = (Math.min.apply(null, ys) + Math.max.apply(null, ys)) / 2;
    var w = (Math.max.apply(null, xs) - Math.min.apply(null, xs)) * 111.32 * Math.cos(lat * Math.PI / 180);
    var h = (Math.max.apply(null, ys) - Math.min.apply(null, ys)) * 110.57;
    if (w > MAX_SIDE_KM + 0.5 || h > MAX_SIDE_KM + 0.5) { status.setValue(t('too_big', {w: w.toFixed(0), h: h.toFixed(0), max: MAX_SIDE_KM})); return; }
    var daily = dailyMosaics(s1Collection(aoi, start, ee.Date(end).advance(1, 'day')), aoi);
    daily.reduceColumns(ee.Reducer.toList(3), ['track', 'day', 'cover']).get('list').evaluate(function (rows, err2) {
      if (err2) { status.setValue(String(err2)); return; }
      var pick = function (minCover) {
        var by = {};
        (rows || []).forEach(function (r) { if (r[2] !== null && r[2] >= minCover) { (by[r[0]] = by[r[0]] || []).push(r[1]); } });
        var best = null;
        for (var k in by) { if (!best || by[k].length > by[best].length) { best = k; } }
        return best ? {track: best, days: by[best].sort()} : null;
      };
      var p = pick(0.9);
      if (!p || p.days.length < 3) { p = pick(0.6) || p; }
      if (!p || p.days.length < 2) { status.setValue(t('no_passes')); return; }
      R = analyse(aoi, p.days, p.track);
      R.track = p.track;
      fetchResults(p);
    });
  });
}

function fetchResults(p) {
  var cols = NAMES_ASSET ? ['wid', 'lat', 'lon', 'area_m2', 'name_en', 'name_te', 'name_hi'] : ['wid', 'lat', 'lon', 'area_m2'];
  var useEos = false;
  var go = function () {
    var statsAll = R.stats;
    if (useEos) { R.eos = eosWaters(aoi); statsAll = statsAll.merge(R.statsOf(R.eos)); }
    R.statsAll = statsAll;
    ee.Dictionary({
      objs: R.objs.reduceColumns(ee.Reducer.toList(cols.length), cols).get('list'),
      stats: statsAll.reduceColumns(ee.Reducer.toList(6), ['sensor', 'wid', 'day', 'water_m2', 'seen_m2', 'full_m2']).get('list'),
      days: R.dayInfo.reduceColumns(ee.Reducer.toList(5), ['day', 'thr', 'tot', 'flood', 'crop']).get('list')
    }).evaluate(function (d, err) {
      if (err) { status.setValue(String(err)); return; }
      var objs = d.objs.map(function (r) { var o = {}; cols.forEach(function (c, i) { o[c] = r[i]; }); return o; });
      var rows = {};
      d.stats.forEach(function (r) { rows[r[0] + '|' + r[1] + '|' + r[2]] = {water: r[3] || 0, seen: r[4] || 0, full: r[5] || 1}; });
      var days = d.days.map(function (r) { return {day: r[0], thr: r[1], tot: r[2], flood: r[3], crop: r[4]}; })
        .sort(function (a, b) { return a.day < b.day ? -1 : 1; });
      var eosDays = useEos ? EOS04_DATES.filter(function (dd) { return d.stats.some(function (r) { return r[0] === 'EOS04' && r[2] === dd && r[4] > 0; }); }) : [];
      client = {objs: objs, rows: rows, info: days, days: days.map(function (x) { return x.day; }), track: p.track, eosDays: eosDays};
      curDay = client.days.length - 1;
      status.setValue(objs.length ? '' : t('no_water'));
      showResults(); drawLayers();
    });
  };
  if (EOS04_ASSET && EOS04_DATES.length) {
    ee.Image(EOS04_ASSET).geometry().intersects(aoi, 100).evaluate(function (hit, err) { useEos = !err && hit; go(); });
  } else { go(); }
}

// ------------------------------ results ------------------------------
function showResults() {
  results.clear();
  if (!client) { return; }
  results.add(ui.Label(t('found', {n: client.days.length, t: client.track, k: client.objs.length}), B));
  if (client.eosDays.length) { results.add(ui.Label(t('sensor_eos', {n: client.eosDays.length}), B)); }
  var dateSel = ui.Select({items: client.days.map(function (d, i) { return {label: d, value: i}; }), value: curDay,
    onChange: function (v) { curDay = v; drawLayers(); showResults(); if (selected) { showCard(selected, true); } }});
  results.add(ui.Panel([ui.Label(t('date') + ':', B), dateSel], ui.Panel.Layout.flow('horizontal')));
  var inf = client.info[curDay];
  results.add(ui.Label(t('floods', {d: inf.day, f: fmt(inf.flood / 1e4, 1), c: fmt(inf.crop / 1e4, 1)}), B));
  var dtab = [['date', t('total')]].concat(client.info.map(function (x) { return [x.day, x.tot / 1e4]; }));
  results.add(ui.Chart(dtab, 'ColumnChart', {title: t('total'), legend: {position: 'none'}, colors: ['#0e7490'],
    height: 180, hAxis: {slantedText: true}, vAxis: {minValue: 0}}));
  results.add(ui.Label(t('bodies'), S));
  results.add(ui.Label(t('click_hint'), {fontSize: '11px', color: '#5b6b7f', margin: '0 8px'}));
  client.objs.slice(0, 15).forEach(function (o) {
    var f = fillOf(o.wid, curDay), s = statusOf(f);
    var b = ui.Button({label: nameOf(o) + ' · ' + fmt(o.area_m2 / 1e4, 1) + ' ha · ' + t('st_' + s) + (f === null ? '' : ' (' + Math.round(f * 100) + '%)'),
                       style: {stretch: 'horizontal', color: '#' + COL[s], margin: '1px 8px'},
                       onClick: function () { showCard(o.wid); }});
    results.add(b);
  });
  var dl = ui.Label('', {fontSize: '12px', margin: '6px 8px'});
  results.add(ui.Button({label: t('download'), onClick: function () {
    R.statsAll.map(function (f) {
      return f.set({water_ha: ee.Number(f.get('water_m2')).divide(1e4), seen_ha: ee.Number(f.get('seen_m2')).divide(1e4),
                    full_ha: ee.Number(f.get('full_m2')).divide(1e4)});
    }).getDownloadURL('csv', ['sensor', 'wid', 'day', 'water_ha', 'seen_ha', 'full_ha'],
                      'jalnetra_' + client.days[0] + '_' + client.days[client.days.length - 1], function (url, err) {
      if (err) { dl.setValue(String(err)); return; }
      dl.setValue(t('dl_ready')); dl.setUrl(url);
    });
  }}));
  results.add(dl);
}

var selLayer = null;
function showCard(wid, noZoom) {
  selected = wid; card.clear();
  var o = client.objs.filter(function (x) { return x.wid === wid; })[0];
  if (!o) { return; }
  var i = curDay, f = fillOf(wid, i), s = statusOf(f), tr = trendOf(wid, i);
  var box = ui.Panel({style: {border: '1px solid #e2e8f0', margin: '8px', padding: '6px'}});
  box.add(ui.Label(nameOf(o) + '  ·  ' + o.wid, {fontSize: '16px', fontWeight: 'bold', margin: '2px 4px'}));
  box.add(ui.Label(fmt(o.lat, 4) + ', ' + fmt(o.lon, 4), {fontSize: '11px', color: '#5b6b7f', margin: '0 4px'}));
  box.add(ui.Label(t('st_' + s), {fontSize: '20px', fontWeight: 'bold', color: '#' + COL[s], margin: '4px'}));
  box.add(ui.Label(t('area', {ha: fmt(o.area_m2 / 1e4, 1), ac: fmt(o.area_m2 / 1e4 * ACRE)}), B));
  if (f !== null) { box.add(ui.Label(t('on', {d: client.days[i], p: Math.round(f * 100), ac: fmt(f * o.area_m2 / 1e4 * ACRE)}), B)); }
  box.add(ui.Label(tr ? t('trend_' + tr.dir) + ' ' + t('was', {p: Math.round(fillOf(wid, tr.j) * 100), d: client.days[tr.j]}) : t('trend_na'), B));
  box.add(ui.Label(seenFrac(wid, i) >= 0.9 ? t('sure_good') : t('sure_fair'), B));
  var head = ['date', 'Sentinel-1'];
  if (client.eosDays.length) { head.push('EOS-04'); }
  var all = client.days.concat(client.eosDays).filter(function (d, k, a) { return a.indexOf(d) === k; }).sort();
  var tab = [head].concat(all.map(function (d) {
    var k = client.days.indexOf(d);
    var row = [d, k >= 0 && fillOf(wid, k) !== null ? Math.round(fillOf(wid, k) * 100) : null];
    if (client.eosDays.length) {
      var r = client.rows['EOS04|' + wid + '|' + d];
      row.push(r && r.seen >= 0.5 * r.full ? Math.round(100 * Math.min(1, r.water / Math.max(r.seen, 1))) : null);
    }
    return row;
  }));
  box.add(ui.Chart(tab, 'LineChart', {title: t('fill_chart'), height: 200, interpolateNulls: true, pointSize: 4,
    colors: ['#0e7490', '#c2410c'], vAxis: {minValue: 0, maxValue: 100}, hAxis: {slantedText: true}}));
  card.add(box);
  var feat = R.objs.filter(ee.Filter.eq('wid', wid));
  if (!noZoom) { map.centerObject(feat, 14); }
  if (selLayer) { map.layers().remove(selLayer); }
  selLayer = ui.Map.Layer(feat.style({color: 'ffffff', fillColor: '00000000', width: 3}), {}, 'selected');
  map.layers().add(selLayer);
}

function drawLayers() {
  map.layers().reset();
  selLayer = null;
  if (!R || !client) { return; }
  var day = client.days[curDay];
  var w = ee.Image(R.waters.filter(ee.Filter.eq('day', day)).first());
  var nw = w.eq(1).and(R.ref.unmask(0).eq(0)).and(R.known.not());
  map.addLayer(R.freq.selfMask(), {min: 0, max: 1, palette: ['c7d2fe', '1e3a8a']}, t('lg_freq'), false);
  map.addLayer(w.selfMask(), {palette: ['2563eb']}, t('lg_water') + ' ' + day, true, 0.7);
  map.addLayer(nw.and(WC.eq(40)).selfMask(), {palette: ['84cc16']}, t('lg_crop'), false);
  map.addLayer(nw.and(WC.neq(40)).selfMask(), {palette: ['dc2626']}, t('lg_flood'), true);
  var colors = {};
  client.objs.forEach(function (o) { colors[o.wid] = COL[statusOf(fillOf(o.wid, curDay))]; });
  var cd = ee.Dictionary(colors);
  var styled = R.objs.map(function (f) {
    var c = ee.String(cd.get(f.get('wid'), '94a3b8'));
    return f.set('style', {color: c, width: 2, fillColor: c.cat('40')});
  }).style({styleProperty: 'style'});
  map.addLayer(styled, {}, 'water bodies');
  map.addLayer(ee.FeatureCollection([ee.Feature(aoi)]).style({color: 'ffffff', fillColor: '00000000', width: 1}), {}, 'area');
}

map.onClick(function (c) {
  if (!R || !client) { return; }
  var pt = ee.Geometry.Point([c.lon, c.lat]);
  R.objs.filterBounds(pt).aggregate_array('wid').evaluate(function (ids) {
    if (ids && ids.length) { showCard(ids[0]); } else { status.setValue(t('nothing_here')); }
  });
});

render();
setAoi(DEMO_AOI);
