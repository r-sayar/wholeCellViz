// ============================================================
// Level 2 - Escher baseline + original encodings layered on top
// Expects globals: TCA_MAP, TCA_RXN_DATA, TCA_META, and window.escher
// ============================================================
(function initEscherTCA(){
  const HOST = document.getElementById('tca-escher') || document.getElementById('escher-tca');
  if(!HOST || !window.escher) return;

  const MAX_PSM = 300;
  const colE = (norm)=>{ // blue light->dark, matches the original d3 scale
    const t=Math.max(0,Math.min(1,norm));
    const lerp=(a,b)=>Math.round(a+(b-a)*t);
    // #93c5fd -> #1a3c6e
    return `rgb(${lerp(0x93,0x1a)},${lerp(0xc5,0x3c)},${lerp(0xfd,0x6e)})`;
  };

  // ---- tooltip: reuse the host page's global tooltip if present ----
  let showTip, moveTip, hideTip;
  if(window.showTip && window.moveTip && window.hideTip){
    showTip=(e,t)=>window.showTip(e, String(t).replace(/\n/g,'<br>'));
    moveTip=window.moveTip; hideTip=window.hideTip;
  } else {
    const tip=document.getElementById('tca-tip');
    showTip=(e,t)=>{tip.textContent=t;tip.style.display='block';moveTip(e);};
    moveTip=(e)=>{tip.style.left=(e.clientX+14)+'px';tip.style.top=(e.clientY+14)+'px';};
    hideTip=()=>{tip.style.display='none';};
  }

  // ---- flux speed model (identical semantics to the old Level 2) ----
  const BASE_SPD=0.28;
  const getSpeed=(norm,k)=>{ const f=0.4+norm*1.6; return BASE_SPD*(1+(f-1)*k); };

  // ---- build the Escher map ----
  const reaction_scale=[
    {type:'min',   color:'#93c5fd', size:12},
    {type:'median',color:'#3b82f6', size:12},
    {type:'max',   color:'#1a3c6e', size:12},
  ];
  const builder = escher.Builder(TCA_MAP, null, null, escher.libs.d3_select(HOST), {
    menu:'zoom',
    scroll_behavior:'none',
    enable_editing:false,
    enable_keys:false,
    enable_tooltips:false,
    never_ask_before_quit:true,
    fill_screen:false,
    reaction_data:TCA_RXN_DATA,
    reaction_styles:['color','text'],          // PSM -> color; uniform width (band conveys range)
    reaction_scale:reaction_scale,
    reaction_no_data_color:'#cbd5e1',
    hide_secondary_metabolites:false,
    first_load_callback:function(){ window.__tcaFirstLoad=true; requestAnimationFrame(()=>decorate(builder)); },
  });
  window.__tcaBuilder = builder;

  // Robust fallback: poll until Escher has drawn its reaction DOM, then decorate.
  let tries=0;
  const poll=setInterval(()=>{
    tries++;
    const svg=HOST.querySelector('svg');
    const drawn = svg && svg.querySelectorAll('#reactions .reaction, #reactions g').length>0;
    if(drawn || tries>40){
      clearInterval(poll);
      if(!window.__tcaEscherReady) decorate(builder);
    }
  },150);

  // map node coords keyed by node id (from our authored map)
  const NODES = TCA_MAP[1].nodes;
  const RXNS  = TCA_MAP[1].reactions;

  function decorate(){
    const svg = HOST.querySelector('svg');
    if(!svg){ return; }
    // Escher's pan/zoom group: <g class="zoom-container"> (fallback to first <g>)
    const zoom = svg.querySelector('g.zoom-container') || svg.querySelector('g');
    if(!zoom){ return; }
    const SVGNS='http://www.w3.org/2000/svg';

    // a single overlay group inside the zoom group => inherits pan/zoom
    let layer = zoom.querySelector('g.tca-overlay');
    if(layer) layer.remove();
    layer=document.createElementNS(SVGNS,'g');
    layer.setAttribute('class','tca-overlay');
    layer.setAttribute('pointer-events','none');
    zoom.appendChild(layer);

    const allParticles=[];
    const arcParticles={};   // bigg -> [particle...]

    // Build, per reaction: a polyline path (src->mid->tgt) in MAP coords,
    // then the 3-layer band + a hidden track for particles.
    Object.values(RXNS).forEach(rx=>{
      const meta=TCA_META[rx.bigg_id]||{};
      const norm=(meta.psm||0)/MAX_PSM;
      const col = meta.hero ? '#d97706' : colE(norm);

      // find src, mid, tgt node ids from the two backbone segments
      let srcId,midId,tgtId;
      Object.values(rx.segments).forEach(s=>{
        const a=NODES[s.from_node_id], b=NODES[s.to_node_id];
        if(!a||!b) return;
        if(b.node_type==='midmarker'){ srcId=s.from_node_id; midId=s.to_node_id; }
        if(a.node_type==='midmarker' && b.node_type==='metabolite' && b.node_is_primary){ tgtId=s.to_node_id; }
      });
      if(srcId==null||midId==null||tgtId==null) return;
      const S=NODES[srcId],M=NODES[midId],T=NODES[tgtId];
      const d=`M${S.x} ${S.y} L${M.x} ${M.y} L${T.x} ${T.y}`;

      const mk=(w,op,extra)=>{
        const p=document.createElementNS(SVGNS,'path');
        p.setAttribute('d',d); p.setAttribute('fill','none');
        p.setAttribute('stroke',col); p.setAttribute('stroke-width',w);
        p.setAttribute('stroke-opacity',op); p.setAttribute('stroke-linecap','round');
        p.setAttribute('stroke-linejoin','round');
        if(extra) for(const k in extra) p.setAttribute(k,extra[k]);
        layer.appendChild(p); return p;
      };
      mk(10,0.12);            // halo (2x estimate)
      mk(5,0.45);             // best estimate
      mk(1.5,0.95);           // lower bound
      if(meta.hero){          // amber hero ring under the band
        const h=mk(14,0.18,{stroke:'#f59e0b'});
        layer.insertBefore(h, layer.firstChild);
      }
      const track=mk(0,0);    // invisible track for getPointAtLength

      // hit target for tooltip (slightly fat, interactive)
      const hit=document.createElementNS(SVGNS,'path');
      hit.setAttribute('d',d); hit.setAttribute('fill','none');
      hit.setAttribute('stroke','transparent'); hit.setAttribute('stroke-width',18);
      hit.setAttribute('pointer-events','stroke'); hit.style.cursor='pointer';
      hit.addEventListener('mouseover',e=>{
        const k=+fluxSlider.value, spd=getSpeed(norm,k);
        showTip(e, `${meta.name}  [${meta.gene}]\n${meta.rxn}\nPSM ${meta.psm}`
          + (meta.cof&&meta.cof.length?`\nproducts: ${meta.cof.join(', ')}`:'')
          + (meta.hero?'\n= Complex II of the ETC (FADH2 direct to chain)':'')
          + `\n\nflux k=${k.toFixed(2)}: ${spd.toFixed(3)} cyc/s (${(1/spd).toFixed(1)} s/cycle)`
          + `\nlower bound: actual expression may be lower than blood PSM`);
      });
      hit.addEventListener('mousemove',moveTip);
      hit.addEventListener('mouseout',hideTip);
      const hitLayer=zoom.querySelector('g.tca-hit')||(()=>{const g=document.createElementNS(SVGNS,'g');g.setAttribute('class','tca-hit');zoom.appendChild(g);return g;})();
      hitLayer.appendChild(hit);

      // particles (2 per reaction)
      arcParticles[rx.bigg_id]=[];
      for(let i=0;i<2;i++){
        const dot=document.createElementNS(SVGNS,'circle');
        dot.setAttribute('r',3.6); dot.setAttribute('fill',col);
        dot.setAttribute('fill-opacity',0.9);
        layer.appendChild(dot);
        const p={t:i/2,speed:BASE_SPD,track,dot};
        allParticles.push(p); arcParticles[rx.bigg_id].push(p);
      }
    });

    // ---- animation loop ----
    let last=null;
    (function loop(ts){
      if(last!=null){
        const dt=Math.min((ts-last)/1000,0.05);
        allParticles.forEach(p=>{
          p.t=(p.t+p.speed*dt)%1;
          const len=p.track.getTotalLength();
          if(len){ const pt=p.track.getPointAtLength(p.t*len);
            p.dot.setAttribute('cx',pt.x); p.dot.setAttribute('cy',pt.y); }
        });
      }
      last=ts; requestAnimationFrame(loop);
    })(0);

    // ---- slider wiring ----
    function fluxLabel(k){
      if(k<0.02) return 'k = 0.00 - equal speed - no flux claim';
      if(k<0.25) return `k = ${k.toFixed(2)} - slight PSM bias`;
      if(k<0.55) return `k = ${k.toFixed(2)} - moderate coupling`;
      if(k<0.85) return `k = ${k.toFixed(2)} - strong coupling`;
      return            `k = ${k.toFixed(2)} - speed proportional to protein (max)`;
    }
    function updateSpeeds(k){
      fluxValEl.textContent=fluxLabel(k);
      Object.values(RXNS).forEach(rx=>{
        const norm=((TCA_META[rx.bigg_id]||{}).psm||0)/MAX_PSM;
        const spd=getSpeed(norm,k);
        (arcParticles[rx.bigg_id]||[]).forEach(p=>p.speed=spd);
      });
    }
    fluxSlider.addEventListener('input',e=>updateSpeeds(+e.target.value));
    updateSpeeds(0);

    window.__tcaEscherReady=true;
  }

  const fluxSlider=document.getElementById('tca-flux');
  const fluxValEl =document.getElementById('tca-flux-val');
})();
