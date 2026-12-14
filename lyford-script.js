let map;
let trees_geojson;
let trees_layer;        // layer group holding the markers that are alive in the current census
let tree_markers = [];  // every tree marker, built once and reused
let ba_data;            // basal area by species and year, from basal_area.json

let year_index = 0;     // index of the census currently shown
let c10;                // species -> color
let rScale;             // DBH (cm) -> marker radius (pixels)
let active = new Set(); // species that are currently selected in the legend
let chart_mode = "rows";  // "rows" = basal area, "counts" = number of trees
let play_timer = null;  // holds the interval while playing

// area chart pieces that need updating when the slider moves
let areaX;
let yearLine;

const default_tree_style = {
    color: "white",
    weight: 0.5,
    opacity: 0.6,
    fillOpacity: 0.75,
    radius: 3
};

const species_names = {
    ACPE: ["Striped maple", "Acer pensylvanicum"],
    ACRU: ["Red maple", "Acer rubrum"],
    ACSA: ["Sugar maple", "Acer saccharum"],
    ALIN: ["Speckled alder", "Alnus incana"],
    AMSP: ["Serviceberry", "Amelanchier sp."],
    BEAL: ["Yellow birch", "Betula alleghaniensis"],
    BELE: ["Black birch", "Betula lenta"],
    BEPA: ["Paper birch", "Betula papyrifera"],
    BEPO: ["Gray birch", "Betula populifolia"],
    CADE: ["American chestnut", "Castanea dentata"],
    FAGR: ["American beech", "Fagus grandifolia"],
    FRAM: ["White ash", "Fraxinus americana"],
    HAVI: ["Witch hazel", "Hamamelis virginiana"],
    NYSY: ["Black gum", "Nyssa sylvatica"],
    PIRU: ["Red spruce", "Picea rubens"],
    PIST: ["Eastern white pine", "Pinus strobus"],
    POGR: ["Bigtooth aspen", "Populus grandidentata"],
    PRSE: ["Black cherry", "Prunus serotina"],
    QUAL: ["White oak", "Quercus alba"],
    QURU: ["Red oak", "Quercus rubra"],
    QUVE: ["Black oak", "Quercus velutina"],
    TSCA: ["Eastern hemlock", "Tsuga canadensis"],
    ULSP: ["Elm", "Ulmus sp."],
    UNK: ["Unknown", ""],
    OTHER: ["Other species", ""]
};

// This is the conductor
Promise.all([
    Promise.resolve(trees_data),
    Promise.resolve(ba_raw)
]).then(([trees, ba]) => {
    trees_geojson = trees;
    ba_data = ba;

    // one color per species group, with "Other" in purple
    c10 = d3.scaleOrdinal()
        .domain(["QURU","ACRU","BEAL","BELE","PIST","FAGR","TSCA","QUVE","OTHER"])
        .range(["#862e2e","#e98d14","#ece934","#868482","#d56cdf","#599dc5","#476118","#494848","#835ec7"]);

    // area of a marker is proportional to the area of the trunk (radius is linear in DBH)
    rScale = d3.scaleLinear().domain([0, 80]).range([1.5, 10]).clamp(true);

    make_maps();
    make_areachart();
    make_legend();
    make_slider();

    update_year(0);
});

// Tree species codes not in the top group are shown as "OTHER"
function species_group(code) {
    return ba_data.species.includes(code) ? code : "OTHER";
}

function species_label(code) {
    const n = species_names[code];
    return n ? `${n[0]} (${code})` : code;
}

function make_maps() {
    // canvas rendering keeps ~3,700 circle markers fast
    map = L.map("map", {preferCanvas: true, zoomSnap: 0.25, maxZoom: 21});

    // maxNativeZoom lets you zoom in past where the tiles stop and stretches the last level
    const topo = L.tileLayer("https://server.arcgisonline.com/ArcGIS/rest/services/World_Topo_Map/MapServer/tile/{z}/{y}/{x}", {
        maxZoom: 21,
        maxNativeZoom: 19,
        attribution: "Tiles &copy; Esri"
    });

    // leaf-on aerial imagery (mostly NAIP); tiles stop at zoom 16, so it is stretched beyond that
    const naip = L.tileLayer("https://basemap.nationalmap.gov/arcgis/rest/services/USGSImageryOnly/MapServer/tile/{z}/{y}/{x}", {
        maxZoom: 21,
        maxNativeZoom: 16,
        attribution: "USGS The National Map: Orthoimagery"
    });

    const darkgray = L.tileLayer("https://server.arcgisonline.com/ArcGIS/rest/services/Canvas/World_Dark_Gray_Base/MapServer/tile/{z}/{y}/{x}", {
        maxZoom: 21,
        maxNativeZoom: 16,
        attribution: "Tiles &copy; Esri"
    });

    const satellite = L.tileLayer("https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/tile/{z}/{y}/{x}", {
        maxZoom: 21,
        maxNativeZoom: 19,
        attribution: "Tiles &copy; Esri"
    });

    const baseMaps = {
        "Dark gray": darkgray,
        "Topographic": topo,
        "Leaf-on imagery (USGS)": naip,
        "Satellite": satellite,
    };

    const layersControl = new L.Control.Layers(baseMaps, null, {collapsed: true, position: "topright"});
    map.addControl(layersControl);

    L.control.scale({position: "bottomleft"}).addTo(map);

    // build one marker per tree, only once
    tree_markers = trees_geojson.features.map(f => {
        const [lng, lat] = f.geometry.coordinates;
        const m = L.circleMarker([lat, lng], {
            ...default_tree_style,
            fillColor: c10(species_group(f.properties.species))
        });
        m.feature = f;
        m.bindPopup(() => make_popup(f.properties)); // popup content is built when the tree is clicked
        return m;
    });

    // zoom to the plot
    map.fitBounds(L.latLngBounds(tree_markers.map(m => m.getLatLng())));
    map.addLayer(darkgray, true);

    trees_layer = L.layerGroup().addTo(map);
    layersControl.addOverlay(trees_layer, "Trees");
    map.on("popupopen", stop_play);  // pause so the popup stays open
}

// Show the trees that are alive in census i, with sizes from that year's DBH
function update_year(i) {
    year_index = i;
    const year = ba_data.years[i];

    map.closePopup();
    trees_layer.clearLayers();

    // biggest trees first, so small trees are drawn on top and stay visible
    const alive = tree_markers
        .filter(m => m.feature.properties.dbh[i] !== null
            && (active.size === 0 || active.has(species_group(m.feature.properties.species))))
        .sort((a, b) => b.feature.properties.dbh[i] - a.feature.properties.dbh[i]);

    alive.forEach(m => {
        m.setRadius(rScale(m.feature.properties.dbh[i]));
        trees_layer.addLayer(m);
    });

    // text around the map and chart
    const row = ba_data.rows[i];
    const total = d3.sum(ba_data.species.filter(is_on), s => row[s]);
    const yearText = year === 1991 ? "1991 (measured 1987-1992)" : year;

    d3.select("#year-label").text(yearText);
    d3.select("#year-slider").property("value", i);
    d3.select("#summary").html(
        `<b>${year}</b>: ${alive.length.toLocaleString()} living trees, ${total.toFixed(1)} m&sup2;/ha basal area`
    );

    // move the vertical line on the area chart
    yearLine
        .attr("x1", areaX(year))
        .attr("x2", areaX(year));
}

function make_slider() {
    d3.select("#year-slider")
        .attr("max", ba_data.years.length - 1)
        .on("input", function() {
            stop_play();
            update_year(+this.value);
        });

    d3.select("#year-ticks")
        .selectAll("span")
        .data(ba_data.years)
        .enter()
        .append("span")
        .text(d => d);
}

// What shows when a tree is clicked: info plus a DBH-over-time chart
function make_popup(p) {
    const names = species_names[p.species] || [p.species, ""];

    const div = document.createElement("div");
    let html = `<strong>${names[0]}</strong>`;
    if (names[1]) html += ` <em>${names[1]}</em>`;
    html += `<br/>Tree ID: ${p.id} &nbsp; Block: ${p.block}<br/>DBH (cm)`;
    div.innerHTML = html;

    const data = ba_data.years.map((year, i) => ({year: year, dbh: p.dbh[i]}));
    const measured = data.filter(d => d.dbh !== null);

    const margin = {top: 15, right: 15, bottom: 30, left: 30};
    const w = 270 - margin.left - margin.right;
    const h = 150 - margin.top - margin.bottom;

    const x = d3.scaleLinear().domain([1965, 2023]).range([0, w]);
    const y = d3.scaleLinear()
        .domain([0, d3.max(measured, d => d.dbh) * 1.15])
        .nice()
        .range([h, 0]);

    const svg = d3.select(div)
        .append("svg")
        .attr("width", 270)
        .attr("height", 160)
        .append("g")
        .attr("transform", `translate(${margin.left}, ${margin.top})`);

    svg.append("g")
        .attr("class", "axis")
        .attr("transform", `translate(0, ${h})`)
        .call(d3.axisBottom(x)
            .tickValues(ba_data.years)
            .tickFormat(d3.format("d")))
        .selectAll("text")
        .attr("transform", "rotate(-45)")
        .style("text-anchor", "end")
        .attr("dx", "-0.5em")
        .attr("dy", "0.2em");

    svg.append("g")
        .attr("class", "axis")
        .call(d3.axisLeft(y).ticks(4));

    // defined() breaks the line where a census has no living measurement
    svg.append("path")
        .datum(data)
        .attr("fill", "none")
        .attr("stroke", "#333")
        .attr("stroke-width", 1.5)
        .attr("d", d3.line()
            .defined(d => d.dbh !== null)
            .x(d => x(d.year))
            .y(d => y(d.dbh)));

    // the census shown on the map gets a bigger dot
    const current = ba_data.years[year_index];

    svg.selectAll("circle")
        .data(measured)
        .enter()
        .append("circle")
        .attr("cx", d => x(d.year))
        .attr("cy", d => y(d.dbh))
        .attr("r", d => d.year === current ? 6 : 3.5)
        .attr("fill", c10(species_group(p.species)))
        .attr("stroke", "#333");

    svg.selectAll(".value")
        .data(measured)
        .enter()
        .append("text")
        .attr("class", "value")
        .attr("x", d => x(d.year))
        .attr("y", d => y(d.dbh) - 9)
        .attr("text-anchor", "middle")
        .attr("font-size", 9)
        .text(d => d.dbh.toFixed(1));

    d3.select(div)
        .append("div")
        .style("font-size", "11px")
        .text("- = no living measurement that census");
    
    const rows = data.map((d, i) => {
        const dbh = d.dbh === null ? "&ndash;" : `${d.dbh.toFixed(1)} cm`;
        return `<tr class="${i === year_index ? "current" : ""}"><td>${d.year}</td><td>${dbh}</td></tr>`;
    }).join("");

    d3.select(div)
        .append("table")
        .attr("class", "popup-table")
        .html(rows);

    return div;
}

// Stacked area chart: basal area (m2/ha) by species at each census
function make_areachart() {
    d3.select("#areachart").selectAll("*").remove();
    const total_w = 600;
    const total_h = 380;
    const margin = {top: 15, right: 20, bottom: 40, left: 60};
    const w = total_w - margin.left - margin.right;
    const h = total_h - margin.top - margin.bottom;

    const stacked = d3.stack().keys(ba_data.species)(ba_data[chart_mode]);

    areaX = d3.scaleLinear()
        .domain(d3.extent(ba_data.years))
        .range([0, w]);

    const yMax = d3.max(stacked[stacked.length - 1], d => d[1]);
    const yScale = d3.scaleLinear()
        .domain([0, yMax])
        .nice()
        .range([h, 0]);

    const area = d3.area()
        .x(d => areaX(d.data.year))
        .y0(d => yScale(d[0]))
        .y1(d => yScale(d[1]));

    let svg = d3.select("#areachart")
        .append("svg")
        .attr("viewBox", `0 0 ${total_w} ${total_h}`)
        .style("width", "100%")
        .style("max-width", "900px")
        .append("g")
        .attr("transform", `translate(${margin.left}, ${margin.top})`);

    svg.selectAll(".layer")
        .data(stacked)
        .enter()
        .append("path")
        .attr("class", "layer")
        .attr("d", area)
        .attr("fill", d => c10(d.key))
        .style("cursor", "pointer")
        .on("click", (event, d) => toggle_species(d.key))
        .append("title")
        .text(d => species_label(d.key));

    const xAxis = d3.axisBottom().scale(areaX)
        .tickValues(ba_data.years)
        .tickFormat(d3.format("d"));
    const yAxis = d3.axisLeft().scale(yScale).ticks(5);

    svg.append("g")
        .attr("class", "x axis")
        .attr("transform", `translate(0, ${h})`)
        .call(xAxis);

    svg.append("g")
        .attr("class", "y axis")
        .call(yAxis)
        .append("text")
        .attr("fill", "black")
        .attr("transform", "rotate(-90)")
        .attr("x", -h / 2)
        .attr("y", -50)
        .style("text-anchor", "middle")
        .text(chart_mode === "rows" ? "Basal area (m\u00B2/ha)" : "Living trees");

    // marks the census year currently shown on the map
    yearLine = svg.append("line")
        .attr("y1", 0)
        .attr("y2", h)
        .attr("stroke", "black")
        .attr("stroke-width", 1.5)
        .attr("stroke-dasharray", "4 3")
        .style("pointer-events", "none");
}

function make_legend() {
    const items = d3.select("#legend")
        .selectAll("div")
        .data(ba_data.species)
        .enter()
        .append("div")
        .attr("class", "legend-item");

    items.append("span")
        .attr("class", "legend-swatch")
        .style("background-color", d => c10(d));

    items.append("span")
        .text(d => species_label(d));
    
    items.style("cursor", "pointer")
        .on("click", (event, s) => toggle_species(s));
}

function is_on(key) {
    return active.size === 0 || active.has(key);
}

// restyle the legend, chart and map to match the current selection
function refresh_selection() {
    d3.selectAll(".legend-item").style("opacity", d => is_on(d) ? 1 : 0.35);
    d3.selectAll(".layer").attr("opacity", d => is_on(d.key) ? 1 : 0.2);
    update_year(year_index);
}

function toggle_species(key) {
    active.has(key) ? active.delete(key) : active.add(key);
    refresh_selection();
}

// clicking empty space clears the selection
document.addEventListener("click", e => {
    if (active.size === 0 || e.target.closest(".legend-item, .layer, #map, #controls, #chart-toggle")) return;
    active.clear();
    refresh_selection();
});

d3.selectAll("#chart-toggle button").on("click", function() {
    chart_mode = this.dataset.mode;
    d3.selectAll("#chart-toggle button").classed("selected", false);
    d3.select(this).classed("selected", true);
    make_areachart();
    refresh_selection();  // restores the highlighting and the year line
});

function stop_play() {
    clearInterval(play_timer);
    play_timer = null;
    d3.select("#play-button").html("&#9654; Play");
}

function start_play() {
    // if already at the last census, start over
    if (year_index === ba_data.years.length - 1) update_year(0);

    d3.select("#play-button").html("&#10074;&#10074; Pause");

    play_timer = setInterval(() => {
        update_year(year_index + 1);
        if (year_index === ba_data.years.length - 1) stop_play();
    }, 1500 / +d3.select("#play-speed").property("value")); // 1.5 seconds per census at speed=1
}

d3.select("#play-button").on("click", () => play_timer ? stop_play() : start_play());

d3.select("#play-speed").on("change", () => {
    if (play_timer) {
        stop_play();
        start_play();
    }
});