/* Scientific plots use D3 7.9.0. All coordinates and series come from render_figures.py. */
const C = {
  bg:"#0b151e", panel:"#11202c", border:"#263c49", grid:"#314552", faint:"#8ca3b1",
  text:"#f1f5f4", sub:"#bacbd4", teal:"#66dfca", gold:"#ffc281", violet:"#beadff",
  sky:"#80c5ff", light:"#e7ecec", warm:"#eea8ac"
};
const toi = data.tracks.some(t => t.mode === "G395H");
const specMode = toi ? "G395H" : "G395M";
const colors = toi ? [C.violet,C.teal,C.gold] : [C.violet,C.gold,C.teal,C.sky];
const seriesName = t => t.mode === "GR700XD" ? (toi ? "SOSS" : "SOSS "+t.visit.slice(-3)) :
                        (toi ? "G395H "+t.detector : "G395M "+t.visit.slice(-3));
const fmt = d3.format(",d");
const signed = (v,places=0) => (v<0?"−":"+")+Math.abs(v).toFixed(places);
const pval = v => v.toPrecision(3).replace("e-","e−");
const round = v => Math.round(v);
function txt(g,x,y,s,size=16,fill=C.text,weight=400,anchor="start") {
  return g.append("text").attr("x",x).attr("y",y).attr("font-size",size).attr("fill",fill)
    .attr("font-weight",weight).attr("text-anchor",anchor).text(s);
}
function rect(g,x,y,w,h,fill,stroke="none",radius=0) {
  return g.append("rect").attr("x",x).attr("y",y).attr("width",w).attr("height",h)
    .attr("rx",radius).attr("fill",fill).attr("stroke",stroke);
}
function rule(g,x1,y1,x2,y2,stroke,width=1,dash=null) {
  return g.append("line").attr("x1",x1).attr("y1",y1).attr("x2",x2).attr("y2",y2)
    .attr("stroke",stroke).attr("stroke-width",width).attr("stroke-dasharray",dash);
}
function point(g,x,y,c,r=3.5,square=false) {
  if(square) return rect(g,x-r,y-r,2*r,2*r,c);
  return g.append("circle").attr("cx",x).attr("cy",y).attr("r",r).attr("fill",c);
}
function line(g,xy,color,width,dash=null) {
  return g.append("path").attr("d",d3.line()(xy)).attr("fill","none").attr("stroke",color)
    .attr("stroke-width",width).attr("stroke-linejoin","round").attr("stroke-linecap","round").attr("stroke-dasharray",dash);
}
function create(w,h) {
  const s=d3.select("main").append("svg").attr("xmlns","http://www.w3.org/2000/svg")
    .attr("width",w).attr("height",h).attr("viewBox","0 0 "+w+" "+h)
    .attr("font-family","Arial, Helvetica, sans-serif").attr("role","img");
  rect(s,0,0,w,h,C.bg);
  return s;
}
function panel(s,x,y,id,title,sub) {
  const g=s.append("g").attr("transform","translate("+x+","+y+")");
  rect(g,0,0,752,389,C.panel,C.border,10);
  txt(g,22,38,id,17,C.teal,700);
  txt(g,52,39,title,24,C.text,600);
  txt(g,22,67,sub,15,C.sub);
  return g;
}
function axes(g,x,y,opt) {
  const left=x.range()[0],right=x.range()[1],base=y.range()[0],top=y.range()[1];
  for(const v of opt.yticks) {
    rule(g,left,y(v),right,y(v),C.grid,0.8);
    txt(g,left-9,y(v)+5,opt.yformat?opt.yformat(v):String(v).replace("-","−"),14,C.sub,400,"end");
  }
  rule(g,left,base,right,base,C.faint,0.8);
  for(const v of opt.xticks) {
    rule(g,x(v),base,x(v),base+5,C.faint);
    txt(g,x(v),base+21,opt.xformat?opt.xformat(v):String(v).replace("-","−"),14,C.sub,400,"middle");
  }
  if(opt.xlabel) txt(g,(left+right)/2,base+43,opt.xlabel,15,C.sub,500,"middle");
  if(opt.ylabel) txt(g,0,0,opt.ylabel,15,C.sub,500,"middle")
    .attr("transform","translate("+opt.ytitleX+","+((top+base)/2)+") rotate(-90)");
}
function key(g,x,y,label,col,dash=null) {
  rule(g,x,y-4,x+23,y-4,col,2.4,dash);
  txt(g,x+30,y,label,14,C.sub);
}
function errorbar(g,x,y,upper,lower,col,square=false,r=3.4) {
  rule(g,x,upper,x,lower,col,1.35);
  rule(g,x-2.8,upper,x+2.8,upper,col,1.1);
  rule(g,x-2.8,lower,x+2.8,lower,col,1.1);
  point(g,x,y,col,r,square);
}
function curves(s) {
  const g=panel(s,36,128,"A","White-light transits","Three-minute means and fitted transits, aligned on each measured midpoint.");
  const x=d3.scaleLinear().domain(toi?[-3.6,3.2]:[-4.0,2.0]).range([153,724]);
  const top=89, bottom=299, lane=(bottom-top)/data.tracks.length;
  for(const [i,t] of data.tracks.entries()) {
    const center=top+i*lane, isDouble=!toi && i===0, c=colors[i];
    const y=d3.scaleLinear().domain(isDouble?[-9800,850]:[-4000,850]).range([center+lane-6,center+2]);
    rule(g,x.range()[0],y(0),x.range()[1],y(0),C.grid,1,"3 4");
    txt(g,22,center+lane*0.39,seriesName(t),15,c,600);
    txt(g,22,center+lane*0.39+18,isDouble?"b + c transit":"transit of "+(toi?"b":"c"),13,C.faint);
    for(const [h,flux] of t.points) point(g,x(h),y(flux),c,2.3);
    line(g,t.points.map(p=>[x(p[0]),y(p[2])]),C.light,1.5);
    const scale= isDouble ? 5000 : 2000, sx=720;
    rule(g,sx,y(0),sx,y(-scale),C.sub,1);
    rule(g,sx-4,y(0),sx,y(0),C.sub,1);
    rule(g,sx-4,y(-scale),sx,y(-scale),C.sub,1);
  }
  axes(g,x,d3.scaleLinear().domain([0,1]).range([303,top]),{xticks:toi?[-3,-2,-1,0,1,2,3]:[-4,-3,-2,-1,0,1,2], yticks:[], xlabel:"Hours from fitted mid-transit"});
  txt(g,22,373,toi?"Each zero is the out-of-transit median. Right-hand bars span 2,000 ppm."
                     :"Right-hand bars span 5,000 ppm for the double transit and 2,000 ppm elsewhere.",14,C.faint);
}
function noise(s) {
  const g=panel(s,812,128,"B","Correlated noise outside transit","Allan variance of adjacent block means, divided by the white-noise prediction.");
  const x=d3.scaleLog().domain([Math.min(.14,d3.min(data.tracks,t=>t.allan[0][0])*.94),30]).range([84,721]);
  const maxY=d3.max(data.tracks,t=>d3.max(t.allan,a=>a[1]));
  const y=d3.scaleLinear().domain([0,Math.max(3,Math.ceil(maxY))]).range([294,103]);
  axes(g,x,y,{xticks:[.25,.5,1,2,4,8,16,24],yticks:y.ticks(5),xlabel:"Averaging time (minutes, log scale)",ylabel:"Variance / (s₁²/m)",ytitleX:27});
  rule(g,84,y(1),721,y(1),C.sub,1.5,"6 4");
  for(const [i,t] of data.tracks.entries()) {
    const arr=t.allan.map(a=>[x(a[0]),y(a[1])]);
    line(g,arr,colors[i],2.4);arr.forEach(a=>point(g,...a,colors[i],3.7));
  }
  for(const [i,t] of data.tracks.entries()) {
    const off=toi?30+i*231:22+i*180;
    key(g,off,369,seriesName(t)+"  β "+t.beta.toFixed(2),colors[i]);
  }
}
function bands(g,x,top,bottom,labels=true) {
  for(const [a,b,col,label] of [[3.2,3.5,C.teal,"3.3 µm"],[4.2,4.5,C.gold,"4.3 µm"]]) {
    rect(g,x(a),top,x(b)-x(a),bottom-top,col).attr("opacity",.085);
    rule(g,x(a),top,x(b),top,col,2.7);
    if(labels) txt(g,(x(a)+x(b))/2,top-7,label,14,col,600,"middle");
  }
}
function spectrum(g,box,small=false) {
  const [left,top,right,bottom]=box;
  const x=d3.scaleLinear().domain([2.8,5.2]).range([left,right]);
  const y=d3.scaleLinear().domain(toi?[3220,3590]:[-165,205]).range([bottom,top]);
  bands(g,x,top,bottom);
  axes(g,x,y,{xticks:[2.8,3.2,3.6,4.0,4.4,4.8,5.2],xformat:v=>v.toFixed(1),yticks:toi?[3250,3350,3450,3550]:[-150,-75,0,75,150],
            xlabel:"Wavelength (µm)",ylabel:toi?"Transit depth (ppm)":"Depth − visit level (ppm)",ytitleX:small?left-64:23});
  const groups=d3.groups(data.spec,d=>d.visit+"/"+d.detector);
  for(const [i,[name,rows]] of groups.entries()) {
    const obsColor=toi?(i===0?C.teal:C.gold):(i===0?C.teal:C.sky);
    if(toi) {
      for(const [h,c,dash,wide] of [["H0",C.sub,"8 5",1.4],["H1",C.violet,"2 4",2.0],["H2",C.sky,"7 3",1.8],["H3",C.warm,null,2.1]]) {
        if(small && (h==="H1"||h==="H2")) continue;
        line(g,rows.map(r=>[x(r.wave),y(r.fit[h])]),c,wide,dash);
      }
    } else {
      rule(g,x.range()[0],y(0),x.range()[1],y(0),C.sub,1.2,"5 5");
    }
    for(const r of rows) {
      const depth=r.depth-(toi?0:r.grey);
      const px=x(r.wave+(toi?0:(i===0?-.009:.009)));
      errorbar(g,px,y(depth),y(depth+r.error),y(depth-r.error),obsColor,i===1,small?3.5:3.3);
    }
  }
}
function spectralPanel(s) {
  const g=panel(s,36,537,"C", specMode+" transmission spectrum",
    toi?"Same-detector contrast at 3.3 µm and 4.3 µm, with G395H-only model fits."
       :"Visits 033 and 032, each with its fitted grey level subtracted.");
  spectrum(g,[90,115,723,284]);
  if(toi) {
    key(g,26,353,"H0 flat",C.sub,"8 5");key(g,159,353,"H1 stellar",C.violet,"2 4");
    key(g,320,353,"H2 molecular",C.sky,"7 3");key(g,503,353,"H3 reduced mixture",C.warm);
    const [meth,carb]=data.direct;
    txt(g,23,377,"3.3 µm direct   "+signed(meth.band_minus_local_continuum_ppm)+" ± "+round(meth.sigma_ppm)+" ppm ("+meth.z.toFixed(2)+"σ)    ·    4.3 µm direct   "+
       signed(carb.band_minus_local_continuum_ppm)+" ± "+round(carb.sigma_ppm)+" ppm",14,C.sub);
  } else {
    point(g,29,346,C.teal,4);txt(g,42,351,"033  ·  Nov 2025",15,C.sub);
    point(g,225,346,C.sky,4,true);txt(g,238,351,"032  ·  Aug 2026",15,C.sub);
    const agree=data.instrument.NIRSpec;
    txt(g,438,351,"χ² = "+agree.chi2.toFixed(1)+" / "+agree.dof+"     p = "+pval(agree.p),16,C.text,600);
    txt(g,23,377,"Error bars are marginal 1σ. The test uses the full wavelength covariance.",14,C.faint);
  }
}
function evidenceRow(g,y,label,value,color=C.text) {
  rule(g,22,y-24,730,y-24,C.border);
  txt(g,22,y,label,16,C.sub);
  txt(g,730,y,value,16,color,600,"end");
}
function candidateControls(s) {
  const g=panel(s,812,537,"D","Adversarial tests at 3.3 µm","A positive methane-shaped amplitude survives two multi-absorber fits.");
  const tests=data.cond.slice(0,3);
  const x=d3.scaleLinear().domain([0,320]).range([249,507]);
  txt(g,246,94,"Template amplitude (ppm)",13,C.faint);
  const labels=["CH₄ template","With DMS, CH₃Cl, C₂H₆","With broad C–H, CH₃Cl, C₂H₆"];
  for(const [i,v] of tests.entries()) {
    const yy=120+i*38,color=[C.teal,C.sky,C.violet][i],a=v.amp_ppm,e=v.sigma_ppm;
    txt(g,22,yy+5,labels[i],15,C.sub);
    rule(g,x(0),yy,x(320),yy,C.grid,.8);
    rule(g,x(a-e),yy,x(a+e),yy,color,3);
    rule(g,x(a-e),yy-5,x(a-e),yy+5,color);rule(g,x(a+e),yy-5,x(a+e),yy+5,color);
    point(g,x(a),yy,color,4);
    txt(g,730,yy+5,signed(a)+" ± "+round(e)+" ppm   "+v.z.toFixed(2)+"σ",16,color,600,"end");
  }
  const v=tests[0],blank=data.blank;
  evidenceRow(g,250,"Odd / even integrations",signed(v.odd_ppm)+" / "+signed(v.even_ppm)+" ppm    p = "+pval(v.split_two_sided_p));
  evidenceRow(g,291,"Shifted transit outside transit",signed(v.mock_ppm,1)+" ppm    p = "+pval(v.mock_two_sided_p));
  evidenceRow(g,332,"Either primary band in blank trials",blank.false_positives+" / "+fmt(blank.trials),C.teal);
  txt(g,22,375,"G395H-wide parity retains structure (empirical p = "+pval(data.visit_parity["jw04711-o002"].empirical_shape_p)+").",14,C.faint);
}
function limitControls(s) {
  const g=panel(s,812,537,"D","Injection recovery","A recovery requires a positive peak of at least 3.5 correlated standard errors.");
  const x=d3.scaleLinear().domain([-5,205]).range([76,445]),y=d3.scaleLinear().domain([-3,104]).range([245,107]);
  axes(g,x,y,{xticks:[0,50,100,150,200],yticks:[0,25,50,75,100],xlabel:"Injected peak (ppm)",ylabel:"Recovered (%)",ytitleX:20});
  for(const [i,k] of ["CH4","CO2"].entries()) {
    const color=i===0?C.teal:C.gold,rows=data.injections.filter(r=>r.gas===k),r100=rows.find(r=>r.injected_ppm===100);
    const coords=rows.map(r=>[x(r.injected_ppm),y(r.fraction*100)]);
    line(g,coords,color,2.4,i===1?"5 3":null);coords.forEach(a=>point(g,...a,color,i===0?4.7:3.0,i===1));
    txt(g,487,120+i*65,i===0?"CH₄ at 100 ppm":"CO₂ at 100 ppm",14,C.sub,500);
    txt(g,487,152+i*65,(100*r100.fraction).toFixed(2)+"%",30,color,600);
  }
  evidenceRow(g,321,"Either primary band in blank trials",data.blank.false_positives+" / "+fmt(data.blank.trials),C.teal);
  txt(g,22,362,"SOSS repeat p = "+pval(data.instrument.SOSS.p)+". Full-spectrum parity p = "+
    pval(data.parity.empirical_shape_p)+".",15,C.sub);
}
function fullFigure() {
  const s=create(1600,999);
  txt(s,36,36,"JWST  /  TRANSMISSION SPECTROSCOPY",15,C.teal,700).attr("letter-spacing",2.1);
  txt(s,36,87,data.name,43,C.text,650);
  txt(s,toi?378:318,84,toi?"One transit carries the 3.3 µm candidate":"Two transits constrain two molecular bands",25,C.sub,400);
  txt(s,1564,40,toi?"GO 4711":"DD 6543  /  GO 7073",16,C.sub,600,"end");
  txt(s,1564,76,"Referee diagnostics  ·  v1.0.0",15,C.faint,400,"end");
  curves(s);noise(s);spectralPanel(s);if(toi) candidateControls(s);else limitControls(s);
  txt(s,36,965,toi?"SOSS has disjoint coverage and a negative 1.66 µm contrast. A second G395H transit can test whether the 3.3 µm feature repeats."
                   :"Under the measured noise model, the one-sided 95% upper limits are "+round(data.bands.CH4_band.upper95_peak_ppm)+" ppm for CH₄ and "+round(data.bands.CO2_band.upper95_peak_ppm)+" ppm for CO₂.",18,C.sub);
  return s;
}
function thumbnail() {
  const s=create(984,520);
  txt(s,34,41,"JWST  /  "+specMode+" TRANSMISSION SPECTROSCOPY",15,C.teal,650).attr("letter-spacing",1.8);
  txt(s,34,91,data.name,41,C.text,650);
  const ch=data.bands.CH4_band,co=data.bands.CO2_band;
  txt(s,34,128,toi?"One transit, a 3.3 µm candidate":"Two transits, two conditional upper limits",23,C.sub);
  spectrum(s,[94,195,671,409],true);
  rule(s,704,167,704,436,C.border,1.5);
  txt(s,726,205,toi?"3.3 µm  ·  direct":"CH₄  ·  3.3 µm",17,C.teal,600);
  txt(s,726,250,toi?signed(data.direct[0].band_minus_local_continuum_ppm)+" ± "+round(data.direct[0].sigma_ppm):round(ch.upper95_peak_ppm)+" ppm",35,C.text,650);
  txt(s,726,278,toi?"ppm  ·  "+data.direct[0].z.toFixed(2)+" local σ":"95% upper limit",17,C.sub);
  txt(s,726,332,toi?"4.3 µm  ·  direct":"CO₂  ·  4.3 µm",17,C.gold,600);
  txt(s,726,376,toi?signed(data.direct[1].band_minus_local_continuum_ppm)+" ± "+round(data.direct[1].sigma_ppm):round(co.upper95_peak_ppm)+" ppm",35,C.text,650);
  txt(s,726,404,toi?"ppm  ·  consistent with zero":"95% upper limit",16,C.sub);
  txt(s,34,491,toi?"NRS1 circles and NRS2 squares. Lines show flat and reduced-mixture fits."
                   :"Observations 033 and 032. Each visit has a free grey level. Bars show 1σ.",15,C.faint);
  return s;
}
async function png(svg,scale,id,filename) {
  const raw=new XMLSerializer().serializeToString(svg.node());
  const img=new Image();
  img.src="data:image/svg+xml;charset=utf-8,"+encodeURIComponent(raw);
  await img.decode();
  const canvas=document.createElement("canvas");
  canvas.width=Number(svg.attr("width"))*scale; canvas.height=Number(svg.attr("height"))*scale;
  canvas.getContext("2d").drawImage(img,0,0,canvas.width,canvas.height);
  const link=document.createElement("a");
  link.id="download-"+id;link.href=canvas.toDataURL("image/png");link.download=filename;
  link.textContent="Download "+filename;document.body.append(link);
}
const full=fullFigure(),thumb=thumbnail();
Promise.all([png(full,2,"figure","ADVERSARIAL_REFEREE_TESTS.png"),
             png(thumb,1,"thumb",(toi?"toi-4336-a-b-jwst":"lhs-1140-c-jwst")+"-thumb.png")])
  .catch(e=>{document.body.append(String(e));});
