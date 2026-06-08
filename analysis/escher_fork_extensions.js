// ============================================================
// Escher Fork Extensions — TCA visualisation features
// Appended after the Escher UMD bundle. Wraps escher.Builder
// so the following new options work natively:
//
//   reaction_band : { enabled, halo_w, mid_w, bound_w }
//   flux_particles: { enabled, count, base_speed }
//   flux_coupling_slider: '<slider-element-id>'
//   flux_coupling_label : '<label-element-id>'
//   hero_reactions : ['SUCDi', ...]   (amber highlight)
//   hero_color     : '#d97706'
//   reaction_metadata: { biggId: { name, gene, rxn, psm, cof } }
//   page_tooltip   : true   → reuse window.showTip / moveTip / hideTip
//   host_element   : DOM node  (container, needed for geometry lookup)
//
// All other options are forwarded unchanged to the original Builder.
// ============================================================
;(function (root) {
  'use strict';

  function setup(escherObj) {
    var _Orig = escherObj.Builder;

    // ---- option defaults ----------------------------------------
    var DEFAULTS = {
      reaction_band:        { enabled: true },
      flux_particles:       { enabled: true, count: 2, base_speed: 0.28 },
      flux_coupling_slider: null,
      flux_coupling_label:  null,
      hero_reactions:       [],
      hero_color:           '#d97706',
      reaction_metadata:    {},
      page_tooltip:         false,
      host_element:         null,
    };

    var EXT_KEYS = Object.keys(DEFAULTS);

    var MAX_RNA = 1.5;   // Tabula Sapiens monocyte RNA ceiling for normalisation
    var MIN_W   = 1.5;   // minimum estimate line width (px)
    var MAX_W   = 14;    // maximum estimate line width (px)

    // ---- colour helper (RNA-normalised blue scale) ---------------
    function colE(norm) {
      var t = Math.max(0, Math.min(1, norm));
      function lerp(a, b) { return Math.round(a + (b - a) * t); }
      return 'rgb(' + lerp(0x93, 0x1a) + ',' + lerp(0xc5, 0x3c) + ',' + lerp(0xfd, 0x6e) + ')';
    }

    // ---- RNA → stroke width (pixels) ----------------------------
    function rnaWidth(rna) {
      return MIN_W + Math.max(0, Math.min(1, (rna || 0) / MAX_RNA)) * (MAX_W - MIN_W);
    }

    // ---- proper arrow polygon along polyline S→M→T ---------------
    // halfW  = half-width of the arrow body
    // headMul = arrowhead half-width = halfW * headMul; head length = halfW * headMul * 1.8
    // Returns a closed SVG path (body + arrowhead) suitable for fill or stroke.
    function arrowPath(S, M, T, halfW, headMul) {
      headMul = headMul || 2.2;
      var headHalfW = halfW * headMul;
      var headLen   = headHalfW * 1.6;

      function perpU(A, B) {
        var dx=B.x-A.x, dy=B.y-A.y, l=Math.sqrt(dx*dx+dy*dy)||1;
        return {x:-dy/l, y:dx/l};
      }
      function dirU(A, B) {
        var dx=B.x-A.x, dy=B.y-A.y, l=Math.sqrt(dx*dx+dy*dy)||1;
        return {x:dx/l, y:dy/l};
      }
      var p1 = perpU(S,M), p2 = perpU(M,T), d2 = dirU(M,T);
      // Miter at M: average + renormalise the two perpendiculars
      var mx=p1.x+p2.x, my=p1.y+p2.y, mn=Math.sqrt(mx*mx+my*my)||1;
      var pm = {x:mx/mn, y:my/mn};
      // arrowhead base point
      var hb = {x:T.x-d2.x*headLen, y:T.y-d2.y*headLen};
      function pt(bx,by,px,py,s,w) {
        return (bx+s*(w||halfW)*px).toFixed(2)+','+(by+s*(w||halfW)*py).toFixed(2);
      }
      return 'M'+pt(S.x,S.y,p1.x,p1.y,1)+
             ' L'+pt(M.x,M.y,pm.x,pm.y,1)+
             ' L'+pt(hb.x,hb.y,p2.x,p2.y,1)+
             ' L'+pt(hb.x,hb.y,p2.x,p2.y,1,headHalfW)+
             ' L'+T.x.toFixed(2)+','+T.y.toFixed(2)+
             ' L'+pt(hb.x,hb.y,p2.x,p2.y,-1,headHalfW)+
             ' L'+pt(hb.x,hb.y,p2.x,p2.y,-1)+
             ' L'+pt(M.x,M.y,pm.x,pm.y,-1)+
             ' L'+pt(S.x,S.y,p1.x,p1.y,-1)+' Z';
    }

    // ---- speed model (identical semantics to original Level 2) ---
    function getSpeed(norm, k, baseSpd) {
      var f = 0.4 + norm * 1.6;
      return baseSpd * (1 + (f - 1) * k);
    }

    // ---- SVGNS shorthand ----------------------------------------
    var NS = 'http://www.w3.org/2000/svg';
    function mkEl(tag, attrs) {
      var el = document.createElementNS(NS, tag);
      for (var k in attrs) el.setAttribute(k, attrs[k]);
      return el;
    }

    // =============================================================
    // Main extension setup — called inside first_load_callback
    // =============================================================
    function applyExtensions(builder, mapData, ext) {
      var host = ext.host_element;
      if (!host) return;
      var svg  = host.querySelector('svg');
      if (!svg) return;
      // Escher's zoom group (confirmed class name in 1.7.3)
      var zoomG = svg.querySelector('g.zoom-g') || svg.querySelector('g');
      if (!zoomG) return;

      var nodes    = (mapData && mapData[1] && mapData[1].nodes)    || {};
      var reactions= (mapData && mapData[1] && mapData[1].reactions) || {};
      var heroSet  = new Set(ext.hero_reactions || []);
      var bandCfg  = ext.reaction_band;
      var partCfg  = ext.flux_particles;
      var meta     = ext.reaction_metadata;

      // ---- tooltip wiring ----------------------------------------
      var showTip, moveTip, hideTip;
      if (ext.page_tooltip && window.showTip && window.moveTip && window.hideTip) {
        showTip = function (e, t) { window.showTip(e, String(t).replace(/\n/g, '<br>')); };
        moveTip = window.moveTip;
        hideTip = window.hideTip;
      } else {
        var tipEl = document.createElement('div');
        tipEl.style.cssText = 'position:fixed;pointer-events:none;z-index:9999;display:none;' +
          'background:#0f172a;color:#fff;font-size:11px;line-height:1.4;padding:7px 9px;' +
          'border-radius:6px;max-width:280px;white-space:pre-line;box-shadow:0 4px 14px rgba(0,0,0,.3)';
        document.body.appendChild(tipEl);
        showTip = function (e, t) { tipEl.textContent = t; tipEl.style.display = 'block'; moveTip(e); };
        moveTip = function (e) { tipEl.style.left = (e.clientX + 14) + 'px'; tipEl.style.top = (e.clientY + 14) + 'px'; };
        hideTip = function ()  { tipEl.style.display = 'none'; };
      }

      // ---- remove old overlays if re-decorating ------------------
      ['tca-overlay', 'tca-hit'].forEach(function (cls) {
        var old = zoomG.querySelector('g.' + cls);
        if (old) old.remove();
      });

      var overlayG = mkEl('g', { 'class': 'tca-overlay', 'pointer-events': 'none' });
      var hitG     = mkEl('g', { 'class': 'tca-hit' });
      zoomG.appendChild(overlayG);
      zoomG.appendChild(hitG);

      // Lift label groups above overlay — poll until Escher has rendered them.
      (function liftLabels(tries) {
        var groups = zoomG.querySelectorAll('.reaction-label-group');
        var nodeLbls = zoomG.querySelectorAll('.node-label');
        if ((groups.length === 0 || nodeLbls.length === 0) && tries > 0) {
          setTimeout(function () { liftLabels(tries - 1); }, 120);
          return;
        }
        Array.from(groups).forEach(function (el) { zoomG.appendChild(el); });
        Array.from(nodeLbls).forEach(function (el) { zoomG.appendChild(el); });
      }(15));

      var allParticles = [];
      var arcParticles = {};   // bigg_id -> [particle, ...]

      // ---- per-reaction setup ------------------------------------
      Object.values(reactions).forEach(function (rx) {
        var bigg   = rx.bigg_id;
        var m      = meta[bigg] || {};
        var rna    = m.rna  || 0.5;    // Tabula Sapiens monocyte mean
        var neut   = m.neut || 0;      // neutrophil mean (tooltip only)
        var norm   = Math.max(0, Math.min(1, rna / MAX_RNA));
        var isHero = heroSet.has(bigg);
        var col    = isHero ? ext.hero_color : colE(norm);
        var estW   = rnaWidth(rna);    // estimate line width ∝ RNA

        // Resolve backbone + cofactor segments
        var srcId = null, midId = null, tgtId = null;
        var backboneSegIds = [];
        var cofactorSegs = []; // {segKey, startNode, endNode} — secondary metabolite branches
        Object.entries(rx.segments).forEach(function (entry) {
          var segKey = entry[0], s = entry[1];
          var a = nodes[s.from_node_id], b = nodes[s.to_node_id];
          if (!a || !b) return;
          if (b.node_type === 'midmarker' && a.node_type === 'metabolite' && a.node_is_primary) {
            srcId = s.from_node_id; midId = s.to_node_id; backboneSegIds.push(segKey);
          } else if (a.node_type === 'midmarker' && b.node_type === 'metabolite' && b.node_is_primary) {
            tgtId = s.to_node_id; backboneSegIds.push(segKey);
          } else if (a.node_type === 'midmarker' && b.node_type === 'metabolite' && !b.node_is_primary) {
            cofactorSegs.push({ segKey: segKey, start: a, end: b }); // output: mid → cofactor
          } else if (b.node_type === 'midmarker' && a.node_type === 'metabolite' && !a.node_is_primary) {
            cofactorSegs.push({ segKey: segKey, start: a, end: b }); // input: cofactor → mid
          }
        });
        if (!srcId || !midId || !tgtId) return;

        // Hide all handled segments (backbone + cofactor branches we're replacing)
        backboneSegIds.concat(cofactorSegs.map(function(c){return c.segKey;})).forEach(function (segKey) {
          var segG = svg.querySelector('g.segment-group#s' + segKey);
          if (segG) segG.style.opacity = '0';
        });

        var S = nodes[srcId], M = nodes[midId], T = nodes[tgtId];
        var dCenter = 'M' + S.x + ' ' + S.y + ' L' + M.x + ' ' + M.y + ' L' + T.x + ' ' + T.y;

        // ---- two-layer arrow encoding --------------------------------
        if (bandCfg && bandCfg.enabled) {
          // Layer 1 — FILLED uncertainty arrow (wider, behind)
          // Width = 2.5× the estimate; represents the uncertainty range
          var uncertD = arrowPath(S, M, T, estW * 2.5);
          overlayG.appendChild(mkEl('path', {
            d: uncertD,
            fill: isHero ? '#f59e0b' : col,
            'fill-opacity': isHero ? 0.55 : 0.38,
            stroke: 'none',
          }));

          // Layer 2 — OUTLINE estimate arrow (narrower, on top, no fill)
          // Width = RNA level; represents the best-estimate expression
          var estD = arrowPath(S, M, T, estW);
          overlayG.appendChild(mkEl('path', {
            d: estD,
            fill: 'none',
            stroke: col,
            'stroke-width': isHero ? 5.0 : 4.0,
            'stroke-opacity': 1.0,
            'stroke-linejoin': 'round',
          }));
        }

        // ---- cofactor / outward branch arrows (same two-layer encoding) --------
        cofactorSegs.forEach(function (cs) {
          var sn = cs.start, en = cs.end;
          var dx = en.x - sn.x, dy = en.y - sn.y;
          var len = Math.sqrt(dx * dx + dy * dy) || 1;
          // Arrow runs from sn outward to en — start slightly past sn so S ≠ M, no tail behind sn
          var Sc = { x: sn.x + dx / len * 2,  y: sn.y + dy / len * 2  };
          var Mc = { x: sn.x + dx * 0.45,      y: sn.y + dy * 0.45     };
          var Tc = { x: en.x, y: en.y };
          var cofW = estW * 0.55;
          overlayG.appendChild(mkEl('path', {
            d: arrowPath(Sc, Mc, Tc, cofW * 2.5),
            fill: col,
            'fill-opacity': isHero ? 0.55 : 0.38,
            stroke: 'none',
          }));
          overlayG.appendChild(mkEl('path', {
            d: arrowPath(Sc, Mc, Tc, cofW),
            fill: 'none',
            stroke: col,
            'stroke-width': isHero ? 5.0 : 4.0,
            'stroke-opacity': 1.0,
            'stroke-linejoin': 'round',
          }));
        });

        // ---- invisible track for getPointAtLength ----------------
        var track = mkEl('path', { d: dCenter, fill: 'none', stroke: 'none' });
        overlayG.appendChild(track);

        // ---- tooltip hit area (use uncertainty arrow shape for full coverage) ---
        var hitD = arrowPath(S, M, T, estW * 2.5);
        var hit = mkEl('path', {
          d: hitD, fill: 'transparent', stroke: 'none',
          'pointer-events': 'fill', cursor: 'pointer',
        });
        hit.addEventListener('mouseover', (function (capturedM, capturedBigg, capturedNorm, capturedRna, capturedNeut, capturedIsHero) {
          return function (e) {
            var k   = ext._currentK || 0;
            var spd = getSpeed(capturedNorm, k, partCfg ? partCfg.base_speed : 0.28);
            var lines = [
              (capturedM.name || capturedBigg) + '  [' + (capturedM.gene || capturedBigg) + ']',
              capturedM.rxn || '',
              'RNA monocyte: ' + capturedRna.toFixed(3) + '  neutrophil: ' + capturedNeut.toFixed(3) + '  (Tabula Sapiens)',
              (capturedM.cof && capturedM.cof.length ? 'products: ' + capturedM.cof.join(', ') : ''),
              (capturedIsHero ? '= Complex II of the ETC (FADH2 direct to chain)' : ''),
              '',
              'flux k=' + k.toFixed(2) + ': ' + spd.toFixed(3) + ' cyc/s (' + (1/spd).toFixed(1) + ' s/cycle)',
              'band width = RNA expression  |  outer border = uncertainty range',
            ].filter(Boolean).join('\n');
            showTip(e, lines);
          };
        }(m, bigg, norm, rna, neut, isHero)));
        hit.addEventListener('mousemove', moveTip);
        hit.addEventListener('mouseout',  hideTip);
        hitG.appendChild(hit);

        // ---- particle dots ----------------------------------------
        if (partCfg && partCfg.enabled) {
          arcParticles[bigg] = [];
          for (var i = 0; i < (partCfg.count || 2); i++) {
            var dot = mkEl('circle', {
              r: Math.max(2.5, estW * 0.45), fill: col, 'fill-opacity': 0.9,
            });
            overlayG.appendChild(dot);
            var p = { t: i / (partCfg.count || 2), speed: partCfg.base_speed, track: track, dot: dot };
            allParticles.push(p);
            arcParticles[bigg].push(p);
          }
        }
      });

      // ---- animation loop ----------------------------------------
      if (partCfg && partCfg.enabled && allParticles.length) {
        var last = null;
        (function loop(ts) {
          if (last !== null) {
            var dt = Math.min((ts - last) / 1000, 0.05);
            allParticles.forEach(function (p) {
              p.t = (p.t + p.speed * dt) % 1;
              var len = p.track.getTotalLength();
              if (len) {
                var pt = p.track.getPointAtLength(p.t * len);
                p.dot.setAttribute('cx', pt.x);
                p.dot.setAttribute('cy', pt.y);
              }
            });
          }
          last = ts;
          requestAnimationFrame(loop);
        })(0);
      }

      // ---- flux-coupling slider ----------------------------------
      ext._currentK = 0;

      function fluxLabel(k) {
        if (k < 0.02) return 'k = 0.00 – equal speed · no flux claim';
        if (k < 0.25) return 'k = ' + k.toFixed(2) + ' – slight mRNA bias';
        if (k < 0.55) return 'k = ' + k.toFixed(2) + ' – moderate coupling';
        if (k < 0.85) return 'k = ' + k.toFixed(2) + ' – strong coupling';
        return             'k = ' + k.toFixed(2) + ' – speed ∝ mRNA (max)';
      }

      function updateSpeeds(k) {
        ext._currentK = k;
        var labelEl = ext.flux_coupling_label && document.getElementById(ext.flux_coupling_label);
        if (labelEl) labelEl.textContent = fluxLabel(k);
        Object.values(reactions).forEach(function (rx) {
          var bigg = rx.bigg_id;
          var norm = Math.max(0, Math.min(1, ((meta[bigg] || {}).rna || 0.5) / MAX_RNA));
          var spd  = getSpeed(norm, k, partCfg ? partCfg.base_speed : 0.28);
          (arcParticles[bigg] || []).forEach(function (p) { p.speed = spd; });
        });
      }

      var sliderEl = ext.flux_coupling_slider && document.getElementById(ext.flux_coupling_slider);
      if (sliderEl) {
        sliderEl.addEventListener('input', function (e) { updateSpeeds(+e.target.value); });
      }
      updateSpeeds(0);

      builder._escherExtReady = true;
    }

    // =============================================================
    // Wrapped Builder — build the function first, then install via
    // Object.defineProperty (needed because escher.Builder is a getter
    // property; configurable:true allows redefining it as a data prop).
    // =============================================================
    var WrappedBuilder = function (mapData, modelData, embeddedCss, selection, options) {
      options = options || {};

      // Extract + default our custom options
      var ext = {};
      EXT_KEYS.forEach(function (k) {
        ext[k] = (k in options) ? options[k] : DEFAULTS[k];
        delete options[k];   // remove from options so Escher doesn't see them
      });

      // Merge reaction_band and flux_particles defaults if passed as true/false
      if (ext.reaction_band === true)  ext.reaction_band  = DEFAULTS.reaction_band;
      if (ext.flux_particles === true) ext.flux_particles = DEFAULTS.flux_particles;

      // Wrap first_load_callback
      var userCb = options.first_load_callback;
      options.first_load_callback = function (builder) {
        if (typeof userCb === 'function') userCb(builder);
        // rAF so Escher's SVG draw has completed
        requestAnimationFrame(function () {
          applyExtensions(builder, mapData, ext);
        });
      };

      return _Orig(mapData, modelData, embeddedCss, selection, options);
    };

    // Copy static properties / prototype chain from original
    try {
      Object.keys(_Orig).forEach(function (k) { WrappedBuilder[k] = _Orig[k]; });
      WrappedBuilder.prototype = _Orig.prototype;
    } catch (e) { /* non-configurable */ }

    // Install — redefine accessor property as a writable data property
    try {
      Object.defineProperty(escherObj, 'Builder', {
        value: WrappedBuilder,
        writable: true,
        configurable: true,
        enumerable: true,
      });
    } catch (e) {
      // Last-resort fallback (e.g. frozen object)
      escherObj.Builder = WrappedBuilder;
    }

    // Tag the fork
    escherObj._fork = 'transcriptome-viz-1.0 (escher@1.7.3)';
  }

  // Run after UMD has assigned window.escher
  if (typeof window !== 'undefined' && window.escher) {
    setup(window.escher);
  } else if (typeof module !== 'undefined' && module.exports) {
    module.exports = setup;
  }

}(typeof window !== 'undefined' ? window : this));
