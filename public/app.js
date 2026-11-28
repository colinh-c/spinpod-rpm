(() => {
  'use strict';
  const model = globalThis.SpinPodModel;
  const el = id => document.getElementById(id);
  const option = (label, id) => new Option(label, id);
  const descriptions = {
    stress: ['Tangential stress from liquid slipping past the particle.', 'Stress'],
    drift: ['Upper bound on movement from the starting position in the rotating pod.', 'Drift bound'],
    acceleration: ['Outward acceleration at the selected radius, in units of Earth gravity.', 'Acceleration'],
  };
  const customFields = {
    diameterUm:'diameter', particleDensity:'density', fluidDensity:'fluid-density',
    viscosity:'viscosity', temperature:'temperature',
  };
  const objectives = Object.fromEntries(Object.entries(model.metrics).map(([key,item]) =>
    [key,{target:key==='stress'?'0.25':'0',tolerance:String(item.tolerance)}]));
  let previousMetric = 'stress';
  let previousMaterial = model.defaults.profileId;
  let customInitialized = false;
  let current = null;
  let index = 0;
  let chartScale = null;

  for (const p of model.profiles) el('material').add(option(p.label,p.id));
  el('material').add(option('Custom material…','custom'));
  for (const v of model.vessels) el('vessel').add(option(v.label,v.id));
  for (const [key,v] of Object.entries(model.metrics)) el('metric').add(option(v.label,key));
  el('material').value = model.defaults.profileId;
  el('vessel').value = model.defaults.vesselId;
  const fmt = (v, digits=6) => {
    if (!Number.isFinite(v)) return '—';
    if (v!==0 && (Math.abs(v)<1e-5 || Math.abs(v)>=1e7)) return Number(v.toPrecision(digits)).toExponential();
    return Number(v.toPrecision(digits)).toLocaleString('en-US',{maximumSignificantDigits:digits,useGrouping:false});
  };

  function readForm() {
    const metric = el('metric').value;
    const material = el('material').value;
    if (metric!==previousMetric) {
      objectives[previousMetric] = {target:el('target').value,tolerance:el('tolerance').value};
      el('target').value = objectives[metric].target;
      el('tolerance').value = objectives[metric].tolerance;
      previousMetric = metric;
    }
    if (material==='custom' && !customInitialized) {
      const base = model.profiles.find(p => p.id===previousMaterial) || model.profiles[0];
      for (const [key,id] of Object.entries(customFields)) el(id).value = base[key];
      customInitialized = true;
    }
    previousMaterial = material;
    el('custom').hidden = material!=='custom';
    const profile = model.profiles.find(p => p.id===material);
    el('material-hint').textContent = profile ? 'Particle density '+fmt(profile.particleDensity,6)+' kg/m³ in water.' :
      'Enter the properties of your particle and liquid.';
    const unit = model.metrics[metric].unit;
    el('metric-hint').textContent = descriptions[metric][0];
    el('tolerance-unit').textContent = el('target-unit').textContent = unit;
    const input = {
      profileId:profile?.id || model.defaults.profileId,vesselId:el('vessel').value,metric,
      target:el('target').value,rpmMin:el('rpm-min').value,rpmMax:el('rpm-max').value,
      rpmStep:el('rpm-step').value,duration:el('duration').value,radiusFraction:el('radius').value,
      tolerance:el('tolerance').value,maxG:el('max-g').value,
    };
    if (!profile) for (const [key,id] of Object.entries(customFields)) input[key]=el(id).value;
    return input;
  }

  function renderTable(rows, unit) {
    const body = document.createDocumentFragment();
    for (const row of rows) {
      const tr = document.createElement('tr');
      const values = [fmt(row.rpm,9),row.eligible ? fmt(row.value,9)+' '+unit : '—',row.eligible?'Included':row.reasons.join(' ')];
      for (const text of values) {
        const td = document.createElement('td');
        td.textContent = text;
        tr.append(td);
      }
      body.append(tr);
    }
    el('value-rows').replaceChildren(body);
  }

  function explain(result, input, unit) {
    const quantity = v => fmt(v,3)+' '+unit;
    const range = result.maximum.value-result.minimum.value;
    const notes = [];
    if (result.minTieCount===result.eligibleCount && result.eligibleCount>1) {
      notes.push('All eligible speeds give the same prediction. The lowest RPM represents the tie.');
    } else if (range>0 && range<=Number(input.tolerance)) {
      notes.push('All eligible speeds are within '+quantity(Number(input.tolerance))+' of each other.');
    } else if (result.minTieCount>1) {
      notes.push(result.minTieCount+' speeds share the minimum. The lowest RPM is shown.');
    }
    if (result.targetPosition==='above' || result.targetPosition==='below') {
      notes.push('Your target is '+quantity(result.mismatch)+' '+result.targetPosition+' the predicted range.');
    } else if (result.mismatch===0) {
      notes.push('The closest speed reaches the entered target.');
    } else {
      notes.push('The closest result is '+quantity(result.mismatch)+' from your target, '+(result.withinTolerance?'within':'outside')+' your tolerance.');
    }
    if (result.closestTieCount>1 && result.closestTieCount!==result.eligibleCount) {
      notes.push(result.closestTieCount+' speeds are equally close to the target.');
    }
    return notes.join(' ');
  }

  function update() {
    let result;
    let input;
    try {
      input = readForm();
      result = model.calculate(input);
      el('search-note').textContent = result.eligibleCount+' of '+result.rows.length+' speeds eligible';
      if (!result.minimum) {
        const reasons = [...new Set(result.rows.flatMap(row=>row.reasons))];
        throw new Error('No eligible speeds in this range. '+reasons.join(' '));
      }
    } catch (error) {
      el('error').textContent = error.message;
      el('error').hidden = false;
      el('calculated').hidden = true;
      el('brownian').textContent = '';
      if (!result) el('search-note').textContent='';
      current=null;
      chartScale=null;
      return;
    }
    const {metric} = input;
    const unit = model.metrics[metric].unit;
    el('error').hidden = true;
    el('calculated').hidden = false;
    el('min-rpm').textContent = fmt(result.minimum.rpm,9);
    el('closest-rpm').textContent = fmt(result.closest.rpm,9);
    el('min-value').textContent = fmt(result.minimum.value)+' '+unit;
    el('closest-value').textContent = fmt(result.closest.value)+' '+unit;
    el('meaning').textContent = explain(result,input,unit);
    el('plot-heading').textContent = descriptions[metric][1]+' by rotation rate';
    el('value-head').textContent = descriptions[metric][1]+' ('+unit+')';
    el('attainable').textContent = 'Eligible range: '+fmt(result.minimum.value,9)+' to '+fmt(result.maximum.value,9)+' '+unit+'.';
    el('brownian').textContent = 'For this material, free-space Brownian motion gives an estimated '+fmt(result.brownian,3)+' µm RMS displacement in 3D over '+fmt(Number(input.duration))+' s.';
    current={result,unit,target:Number(input.target)};
    index=result.rows.indexOf(result.closest);
    renderTable(result.rows,unit);
    drawChart();
  }

  function drawChart() {
    if (!current) return;
    const canvas=el('plot');
    const {result,unit,target}=current;
    const width=canvas.clientWidth, height=canvas.clientHeight;
    if (!width || !height) return;
    const ratio=window.devicePixelRatio||1;
    canvas.width=Math.round(width*ratio);
    canvas.height=Math.round(height*ratio);
    const ctx=canvas.getContext('2d');
    if (!ctx) return;
    ctx.scale(ratio,ratio);
    ctx.font='12px "Segoe UI", Arial, sans-serif';
    const top=24, bottom=height-22;
    const points=result.rows;
    const dataMax=result.maximum.value;
    const targetVisible=dataMax===0 || target<=1.5*dataMax;
    el('target-key').hidden=!targetVisible;
    const ref=Math.max(dataMax,targetVisible?target:0) || 1;
    const decade=Math.pow(10,Math.floor(Math.log10(ref)));
    const ceiling=ref/decade;
    const topValue=(Math.ceil(ceiling*2)/2)*decade;
    const ticks=[0,topValue/2,topValue];
    const left=Math.max(38,...ticks.map(v=>ctx.measureText(fmt(v,4)).width+8));
    const right=width-18;
    const rpmMin=points[0].rpm,rpmMax=points[points.length-1].rpm;
    const x=rpm=>rpmMax===rpmMin?(left+right)/2:left+(rpm-rpmMin)/(rpmMax-rpmMin)*(right-left);
    const y=v=>bottom-v/topValue*(bottom-top);
    chartScale={x};
    ctx.textBaseline='middle';
    ctx.fillStyle='#526563';ctx.textAlign='left';ctx.fillText(unit,2,8);
    for (const tick of ticks) {
      const pos=y(tick);
      ctx.strokeStyle='#dce4e0';ctx.beginPath();ctx.moveTo(left,pos);ctx.lineTo(right,pos);ctx.stroke();
      ctx.textAlign='right';ctx.fillText(fmt(tick,4),left-7,pos);
    }
    const desiredSpacing=(rpmMax-rpmMin)/(width<360?2:4);
    const magnitude=10**Math.floor(Math.log10(desiredSpacing||1));
    const tickSpacing=([1,2,5,10].find(n=>n*magnitude>=desiredSpacing)||10)*magnitude;
    const rpmLabels=[rpmMin];
    if (rpmMax>rpmMin) {
      const first=Math.ceil(rpmMin/tickSpacing)*tickSpacing;
      for (let i=0;i<8;i++) {
        const rpm=first+i*tickSpacing;
        if (rpm>=rpmMax) break;
        if (x(rpm)-x(rpmMin)>32 && x(rpmMax)-x(rpm)>32) rpmLabels.push(rpm);
      }
      rpmLabels.push(rpmMax);
    }
    ctx.textAlign='center';
    for (const rpm of rpmLabels) ctx.fillText(fmt(rpm,5),x(rpm),bottom+13);
    if (targetVisible) {
      ctx.strokeStyle='#6c7f78';ctx.lineWidth=1.4;ctx.setLineDash([5,4]);ctx.beginPath();ctx.moveTo(left,y(target));ctx.lineTo(right,y(target));ctx.stroke();ctx.setLineDash([]);
    }
    ctx.strokeStyle='#087365';ctx.lineWidth=2.2;ctx.beginPath();
    let connected=false;
    for (const p of points) {
      if (!p.eligible) {connected=false;continue;}
      if (connected) ctx.lineTo(x(p.rpm),y(p.value)); else ctx.moveTo(x(p.rpm),y(p.value));
      connected=true;
    }
    ctx.stroke();
    for (const p of points) {
      if (!p.eligible) continue;
      ctx.fillStyle='#087365';ctx.beginPath();ctx.arc(x(p.rpm),y(p.value),points.length>60?1.15:2.5,0,2*Math.PI);ctx.fill();
    }
    const selected=points[index];
    if (selected.eligible) {
      ctx.fillStyle='#fff';ctx.strokeStyle='#086d60';ctx.lineWidth=2.2;
      ctx.beginPath();ctx.arc(x(selected.rpm),y(selected.value),4.4,0,2*Math.PI);ctx.fill();ctx.stroke();
    }
    el('inspector').textContent=fmt(selected.rpm,8)+' RPM · '+(selected.eligible?fmt(selected.value,8)+' '+unit:'excluded');
  }
  el('setup').addEventListener('input',update);
  el('setup').addEventListener('submit',event=>event.preventDefault());
  el('plot').addEventListener('pointermove',event=>{
    if (!chartScale || !current) return;
    const localX=event.clientX-el('plot').getBoundingClientRect().left;
    const points=current.result.rows;
    let nearest=0;
    for (let i=1;i<points.length;i++) if (Math.abs(chartScale.x(points[i].rpm)-localX)<Math.abs(chartScale.x(points[nearest].rpm)-localX)) nearest=i;
    if (nearest!==index) {index=nearest;drawChart();}
  });
  el('plot').addEventListener('keydown',event=>{
    if (!current || !['ArrowLeft','ArrowRight','Home','End'].includes(event.key)) return;
    event.preventDefault();
    const last=current.result.rows.length-1;
    if (event.key==='Home') index=0;
    if (event.key==='End') index=last;
    if (event.key==='ArrowLeft') index=Math.max(0,index-1);
    if (event.key==='ArrowRight') index=Math.min(last,index+1);
    drawChart();
  });
  new ResizeObserver(drawChart).observe(el('plot').parentElement);
  update();
})();
