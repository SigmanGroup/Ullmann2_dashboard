const FP_OPTIONS=JSON.stringify({radius:2,nBits:2048});
let DATA=null,RDKit=null;

const $=id=>document.getElementById(id);
function status(s,bad=false){$("status").textContent=s;$("status").style.color=bad?"#b42318":"#667085"}

function bitsFromString(fp){
  const s=new Set();
  for(let i=0;i<fp.length;i++) if(fp[i]==="1") s.add(i);
  return s;
}
function tanimoto(a,b){
  let inter=0;
  for(const x of a) if(b.has(x)) inter++;
  return inter/(a.size+b.size-inter || 1);
}
function molInfo(smiles){
  const mol=RDKit.get_mol(smiles);
  if(!mol) throw new Error("Invalid SMILES");
  const canonical=mol.get_smiles();
  const fp=bitsFromString(mol.get_morgan_fp(FP_OPTIONS));
  const svg=mol.get_svg(300,180);
  mol.delete();
  return {canonical,fp,svg};
}
function matchLibrary(q,library,canonKey){
  let exact=library.find(r=>r.canonical_smiles===q.canonical);
  if(exact) return {row:exact,score:1,exact:true};
  let best=null,bestScore=-1;
  for(const r of library){
    const b=new Set(r.fp_onbits||[]);
    const score=tanimoto(q.fp,b);
    if(score>bestScore){bestScore=score;best=r}
  }
  return {row:best,score:bestScore,exact:false};
}
function info(target,m,kind){
  const r=m.row, el=$(target); el.replaceChildren();
  const add=(k,v)=>{const line=document.createElement('div');line.className='info-line';const b=document.createElement('b');b.textContent=k+': ';line.append(b,document.createTextNode(String(v)));el.append(line);};
  add('Match',m.exact?'Exact library match':'Closest library analogue');
  add('Library ID',kind==='amine'?r.Numerical_ID:r.id);
  if(kind==='amine'&&r.Compound_Name)add('Name',r.Compound_Name);
  add('Tanimoto similarity',m.score.toFixed(3));add('Matched SMILES',r.canonical_smiles);
  $(kind==='amine'?'matchedAmineSvg':'matchedBromideSvg').innerHTML=renderSmilesSVG(r.canonical_smiles,300,180);
}
function number(v){if(v===null||v===undefined||v==='')throw Error('Matched library entry is missing a required descriptor.');const n=Number(v);if(!Number.isFinite(n))throw Error('Invalid descriptor value in library.');return n;}
function project(am,br){const p=DATA.pca;const av=p.am_columns.map(c=>number(am[c.slice(3)])),bv=p.br_columns.map(c=>number(br[c.slice(3)]));const z=[...av.map((v,i)=>(v-p.amine_mean[i])/p.amine_scale[i]),...bv.map((v,i)=>(v-p.bromide_mean[i])/p.bromide_scale[i])];return p.components.map(c=>c.reduce((sum,w,i)=>sum+w*(z[i]-p.center[i]),0));}
function probability(x,y){const b=DATA.model.coefficients;const z=b[0]+b[1]*x+b[2]*y+b[3]*x*x+b[4]*x*y+b[5]*y*y;return z>=0?1/(1+Math.exp(-z)):Math.exp(z)/(1+Math.exp(z));}
const config={responsive:true,displaylogo:false};
const activeColor='#2166AC',inactiveColor='#A8DDB5';
function thresholdPlot(user=null){
 const traces=[];for(const group of ['HTE Round 1','HTE Round 2','External validation']){
 const pts=DATA.threshold_points.filter(p=>p.group===group);const ext=group==='External validation';
 traces.push({x:pts.map(p=>p.x),y:pts.map(p=>p.y),text:pts.map(p=>p.product),customdata:pts,mode:'markers',type:'scatter',name:group,marker:{size:ext?13:10,symbol:ext?'x':group==='HTE Round 1'?'circle':'diamond',color:pts.map(p=>p.active?activeColor:inactiveColor),line:{color:ext?'black':'grey',width:ext?1.3:0.7}},hovertemplate:'<b>%{text}</b><br>Amine lone-pair energy: %{x:.5f}<br>Average yield: %{y:.1f}%<extra></extra>'});}
 const shapes=[{type:'line',x0:DATA.thresholds.x,x1:DATA.thresholds.x,y0:0,y1:1,yref:'paper',line:{color:'black',dash:'dash',width:1.5}},{type:'line',y0:20,y1:20,x0:0,x1:1,xref:'paper',line:{color:'grey',dash:'dot',width:1.2}}];
 const annotations=[{x:DATA.thresholds.x,y:1,yref:'paper',text:'−0.344',showarrow:false,yshift:12},{x:1,xref:'paper',y:20,text:'20% yield',showarrow:false,xanchor:'right',yshift:10}];
 if(user){shapes.push({type:'line',x0:user.x,x1:user.x,y0:0,y1:1,yref:'paper',line:{color:'red',width:2}});annotations.push({x:user.x,y:1,yref:'paper',text:user.analogue?'Matched analogue':'User input',font:{color:'red'},showarrow:false,yshift:30});}
 const xs=DATA.threshold_points.map(p=>p.x).concat([DATA.thresholds.x]);if(user)xs.push(user.x);const lo=Math.min(...xs),hi=Math.max(...xs),pad=(hi-lo)*.08;
 return Plotly.react('thresholdPlot',traces,{margin:{l:75,r:30,t:95,b:65},hovermode:'closest',xaxis:{title:'Amine NBO lone-pair energy (minimum)',range:[lo-pad,hi+pad]},yaxis:{title:'Average yield (%)',range:[-5,105]},shapes,annotations,legend:{orientation:'h',x:.5,xanchor:'center',y:1.18,yanchor:'bottom'}},config).then(()=>attachStructureHover('thresholdPlot'));
}
function renderSmilesSVG(smiles, width=210, height=130){
  if(!smiles || !RDKit) return "";
  try{
    const mol = RDKit.get_mol(smiles);
    if(!mol) return "";
    const svg = mol.get_svg(width, height);
    mol.delete();
    return svg;
  }catch(e){
    console.warn("Could not render structure", e);
    return "";
  }
}

function showStructureHover(pointData, evt){
  const card = document.getElementById("structure-hover");
  if(!card || !pointData) return;

  const amine = pointData.amine_smiles || "";
  const bromide = pointData.bromide_smiles || "";
  const product = pointData.product || "";

  if(!amine && !bromide){
    card.classList.add("hidden-hover");
    return;
  }

  document.getElementById("hover-product").textContent = product;
  document.getElementById("hover-amine-svg").innerHTML = renderSmilesSVG(amine);
  document.getElementById("hover-bromide-svg").innerHTML = renderSmilesSVG(bromide);
  document.getElementById("hover-amine-smiles").textContent = amine;
  document.getElementById("hover-bromide-smiles").textContent = bromide;

  card.classList.remove("hidden-hover");

  // Place near pointer but keep inside viewport.
  const pad = 14;
  const w = 470;
  const h = 270;
  let x = (evt && evt.clientX ? evt.clientX : 40) + 16;
  let y = (evt && evt.clientY ? evt.clientY : 40) + 16;

  if(x + w > window.innerWidth - pad) x = Math.max(pad, x - w - 32);
  if(y + h > window.innerHeight - pad) y = Math.max(pad, window.innerHeight - h - pad);

  card.style.left = `${x}px`;
  card.style.top = `${y}px`;
}

function hideStructureHover(){
  const card = document.getElementById("structure-hover");
  if(card) card.classList.add("hidden-hover");
}

function attachStructureHover(plotId){
  const plot = document.getElementById(plotId);
  if(!plot || plot.__structureHoverAttached) return;
  plot.__structureHoverAttached = true;

  plot.on("plotly_hover", ev => {
    const p = ev.points && ev.points[0];
    if(!p || !p.customdata) return hideStructureHover();

    // customdata is an object for these traces
    showStructureHover(p.customdata, ev.event);
  });

  plot.on("plotly_unhover", hideStructureHover);
}

function pcaPlot(user=null){
 const pts=DATA.pca_points;const xs=pts.map(p=>p.pc1),ys=pts.map(p=>p.pc2);if(user){xs.push(user.pc[0]);ys.push(user.pc[1]);}const midx=(Math.max(...xs)+Math.min(...xs))/2,midy=(Math.max(...ys)+Math.min(...ys))/2;const half=Math.max(Math.max(...xs)-Math.min(...xs),Math.max(...ys)-Math.min(...ys))/2+.6;const xr=[midx-half,midx+half],yr=[midy-half,midy+half];const grid=(r)=>Array.from({length:151},(_,i)=>r[0]+(r[1]-r[0])*i/150);const gx=grid(xr),gy=grid(yr),z=gy.map(y=>gx.map(x=>probability(x,y)));
 const traces=[{type:'heatmap',x:gx,y:gy,z,zmin:0,zmax:1,colorscale:'GnBu',colorbar:{title:'P(active)',tickformat:'.0%'},hovertemplate:'PC1: %{x:.2f}<br>PC2: %{y:.2f}<br>Model probability: %{z:.1%}<extra></extra>',showscale:true},{type:'contour',x:gx,y:gy,z,autocontour:false,contours:{start:.5,end:.5,size:.1,coloring:'lines'},line:{color:'black',dash:'dash',width:1.5},showscale:false,hoverinfo:'skip',name:'50% boundary',showlegend:false}];
 for(const group of ['tested','validation']){const a=pts.filter(p=>p.group===group);const ext=group==='validation';traces.push({x:a.map(p=>p.pc1),y:a.map(p=>p.pc2),text:a.map(p=>p.product),customdata:a.map(p=>({...p,probability:probability(p.pc1,p.pc2)})),mode:ext?'markers+text':'markers',type:'scatter',textposition:'bottom right',name:ext?'External validation':'HTE1 + HTE2',marker:{size:a.map(p=>Math.max(ext?8:5,2*Math.sqrt(Math.max(0,p.yield)*7/Math.PI))),sizemode:'diameter',color:ext?'steelblue':'sandybrown',opacity:.9,line:{color:ext?'black':'grey',width:ext?1.2:.7}},hovertemplate:'<b>%{text}</b><br>PC1: %{x:.3f}<br>PC2: %{y:.3f}<br>Average yield: %{customdata.yield:.1f}%<br>Model probability: %{customdata.probability:.1%}<extra></extra>'});}
 if(user)traces.push({x:[user.pc[0]],y:[user.pc[1]],mode:'markers+text',text:[user.analogue?'Matched analogue':'User input'],textposition:'top right',type:'scatter',name:'Input projection',marker:{size:17,color:'red',line:{color:'black',width:2}},hovertemplate:'PC1: %{x:.3f}<br>PC2: %{y:.3f}<extra></extra>'});
 return Plotly.react('pcaPlot',traces,{margin:{l:65,r:90,t:75,b:60},plot_bgcolor:'white',paper_bgcolor:'white',xaxis:{title:'PC1',range:xr,showline:true,mirror:true,showgrid:false,zeroline:false},yaxis:{title:'PC2',range:yr,scaleanchor:'x',scaleratio:1,showline:true,mirror:true,showgrid:false,zeroline:false},legend:{orientation:'h',x:.5,xanchor:'center',y:1.12,yanchor:'bottom'},hovermode:'closest'},config).then(()=>attachStructureHover('pcaPlot'));
}
async function analyze(){
 const go=$('go');go.disabled=true; $('matches').classList.add('hidden');$('results').classList.add('hidden');$('prediction').textContent='Waiting for input';$('prediction').className='badge';
 try{const as=$('amine').value.trim(),bs=$('bromide').value.trim();if(!as||!bs)throw Error('Please enter both SMILES.');status('Analyzing…');const aq=molInfo(as),bq=molInfo(bs);const am=matchLibrary(aq,DATA.amines),br=matchLibrary(bq,DATA.bromides);if(!am.row||!br.row)throw Error('No library match found.');const analogue=!am.exact||!br.exact;
 $('amineSvg').innerHTML=aq.svg;$('bromideSvg').innerHTML=bq.svg;info('amineInfo',am,'amine');info('bromideInfo',br,'bromide');$('matches').classList.remove('hidden');
 const x=number(am.row.NBO_LP_energy_N1_min),pc=project(am.row,br.row),p=probability(...pc),inside=x<DATA.thresholds.x;
 $('analogueWarning').classList.toggle('hidden',!analogue);$('lpValue').textContent=x.toFixed(5);$('prediction').textContent=inside?'Satisfies descriptor criterion':'Does not satisfy descriptor criterion';$('prediction').className='badge '+(inside?'good':'bad');$('probability').textContent=(p*100).toFixed(1)+'%';$('classResult').textContent=p>=.5?'Predicted active':'Predicted inactive';$('pcValue').textContent=pc.map(v=>v.toFixed(3)).join(', ');$('results').classList.remove('hidden');await Promise.all([thresholdPlot({x,analogue}),pcaPlot({pc,analogue})]);status(analogue?'Complete — one or both substrates represented by closest library analogues.':'Complete — exact library matches.');
 }catch(e){await Promise.all([thresholdPlot(),pcaPlot()]);status(e.message,true);console.error(e);}finally{go.disabled=false;}
}
Promise.all([fetch('data/dashboard_data.json').then(r=>{if(!r.ok)throw Error('Data file not found');return r.json();}),initRDKitModule()]).then(async ([data,rdkit])=>{DATA=data;RDKit=rdkit;await Promise.all([thresholdPlot(),pcaPlot()]);$('go').disabled=false;$('go').textContent='Analyze';status('Ready.');}).catch(e=>status('Could not load dashboard: '+e.message,true));
$('go').addEventListener('click',analyze);
