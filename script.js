(()=>{
const TAU=Math.PI*2, D2R=Math.PI/180;
const cv=document.getElementById('sky'), ctx=cv.getContext('2d');
const reduce=matchMedia('(prefers-reduced-motion: reduce)').matches;
const u=a=>[Math.cos(a),Math.sin(a)];
const sx=(...p)=>p.reduce((s,v,i)=>s+v/Math.pow(60,i),0);
const sexa=x=>{const d=Math.floor(x+1e-9),m=Math.round((x-d)*60);return m?`${d};${String(m).padStart(2,'0')}`:`${d}`};

/* ===================== calendars ===================== */
function julianToJD(y,m,d){if(m<=2){y-=1;m+=12}return Math.floor(365.25*(y+4716))+Math.floor(30.6001*(m+1))+d-1524.5}
function gregToJD(y,m,d){if(m<=2){y-=1;m+=12}const A=Math.floor(y/100),B=2-A+Math.floor(A/4);return Math.floor(365.25*(y+4716))+Math.floor(30.6001*(m+1))+d+B-1524.5}
function jdToCal(jd,greg){const Z=Math.floor(jd+.5);let A=Z;if(greg){const al=Math.floor((Z-1867216.25)/36524.25);A=Z+1+al-Math.floor(al/4)}
  const B=A+1524,C=Math.floor((B-122.1)/365.25),Dd=Math.floor(365.25*C),E=Math.floor((B-Dd)/30.6001);
  const day=B-Dd-Math.floor(30.6001*E),month=E<14?E-1:E-13,year=month>2?C-4716:C-4715;return{year,month,day}}
const MONTHS=['January','February','March','April','May','June','July','August','September','October','November','December'];
function calDate(jd,greg=false,ad=true){const j=jdToCal(jd,greg);return `${j.day} ${MONTHS[j.month-1]} ${j.year>0?(ad?'AD ':'')+j.year:(1-j.year)+' BC'}`}

/* ===================== modern mean longitudes (used only for starting positions, disclosed) ===================== */
const MOD={mercury:[252.25,.24085],venus:[181.98,.61520],earth:[100.46,1],mars:[355.45,1.88085],jupiter:[34.40,11.862],saturn:[49.94,29.457],moon:[218.32,27.32166/365.25]};
function startLons(jd){const y=(jd-2451545)/365.25,prec=50.29/3600*y,o={};for(const k in MOD)o[k]=((MOD[k][0]+360*y/MOD[k][1]+prec)%360+360)%360;return o}

/* ===================== PTOLEMY: Almagest ===================== */
const NAB_JD=1448638;
const SUN_MM=sx(0,59,8,17,13,12,31);
const SUN={L0:330+45/60,e:2.5,A:65.5};
const PL={
  saturn :{lon:sx(0,2,0,33,31,28,51), anom:sx(0,57,7,43,41,43,40), L0:296+43/60, a0:34+2/60,  A0:224+10/60, e:3+25/60, r:6.5, book:'XI'},
  jupiter:{lon:sx(0,4,59,14,26,46,31),anom:sx(0,54,9,2,46,26,0),   L0:184+41/60, a0:146+4/60, A0:152+9/60,  e:2.75,    r:11.5,book:'XI'},
  mars   :{lon:sx(0,31,26,36,53,51,33),anom:sx(0,27,41,40,19,20,58),L0:3+32/60,  a0:327+13/60,A0:106+40/60, e:6,       r:39.5,book:'X'},
  venus  :{lon:SUN_MM, anom:sx(0,36,59,25,53,11,28), L0:330+45/60, a0:71+7/60,  A0:46+10/60,  e:1.25, r:43+10/60,book:'X'},
  mercury:{lon:SUN_MM, anom:sx(3,6,24,6,59,35,50),   L0:330+45/60, a0:21+55/60, A0:181+10/60, e:3,    r:22.5,crank:true,book:'IX'}
};
const MOON={lon:sx(13,10,34,58,33,30,30),anom:sx(13,3,53,56,17,51,59),elong:sx(12,11,26,41,20,17,59),L0:41+22/60,a0:268+49/60,n0:70+37/60,ecc:10+19/60,R:49+41/60,r:5.25};
const OPT={epi:true,ecc:true,equ:true,cmove:true,tride:true,kell:true,kspd:true};
const pure=()=>era==='ptolemy'?OPT.epi&&OPT.ecc&&OPT.equ:era==='copernicus'?OPT.cmove:era==='tycho'?OPT.tride:OPT.kell&&OPT.kspd;
function ptolemy(name,d){
  if(name==='sun'){const D=OPT.ecc?[SUN.e*Math.cos(SUN.A*D2R),SUN.e*Math.sin(SUN.A*D2R)]:[0,0],m=u((SUN.L0+SUN_MM*d)*D2R);
    return{D,R:60,Q:null,K:null,r:0,p:[D[0]+60*m[0],D[1]+60*m[1]]};}
  if(name==='moon'){
    const lm=(MOON.L0+MOON.lon*d)*D2R,al=(MOON.a0+MOON.anom*d)*D2R,et=(MOON.n0+MOON.elong*d)*D2R,ls=lm-et;
    const C=OPT.ecc?[MOON.ecc*Math.cos(ls-et),MOON.ecc*Math.sin(ls-et)]:[0,0],v=u(lm);
    const cu=C[0]*v[0]+C[1]*v[1],t=cu+Math.sqrt(cu*cu-(C[0]**2+C[1]**2)+MOON.R**2),K=[t*v[0],t*v[1]];
    const phi=Math.atan2(K[1]+C[1],K[0]+C[0]),r=OPT.epi?MOON.r:0,w=u(phi-al);
    return{D:C,R:MOON.R,Q:null,K,r,p:[K[0]+r*w[0],K[1]+r*w[1]]};
  }
  const o=PL[name],lam=(o.L0+o.lon*d)*D2R,al=(o.a0+o.anom*d)*D2R,A=(o.A0+d/36500)*D2R,ua=u(A);
  let D,Q;
  if(o.crank){const C=[2*o.e*ua[0],2*o.e*ua[1]],th=2*A-lam;D=OPT.ecc?[C[0]+o.e*Math.cos(th),C[1]+o.e*Math.sin(th)]:[0,0];Q=OPT.equ?[o.e*ua[0],o.e*ua[1]]:D}
  else{D=OPT.ecc?[o.e*ua[0],o.e*ua[1]]:[0,0];Q=OPT.equ?[2*o.e*ua[0],2*o.e*ua[1]]:D}
  const v=u(lam),w=[Q[0]-D[0],Q[1]-D[1]],wu=w[0]*v[0]+w[1]*v[1];
  const t=-wu+Math.sqrt(wu*wu-(w[0]**2+w[1]**2)+3600),K=[Q[0]+t*v[0],Q[1]+t*v[1]];
  const r=OPT.epi?o.r:0,e=u(lam+al);
  return{D,R:60,Q,K,r,p:[K[0]+r*e[0],K[1]+r*e[1]]};
}
const PT=[
  {k:'moon',n:'Moon',s:.105,c:'#dfe6f0',len:27.3,step:.05,r:2.6},
  {k:'mercury',n:'Mercury',s:.19,c:'#c6d4c4',len:600,step:1,r:2.4},
  {k:'venus',n:'Venus',s:.30,c:'#f6ebc9',len:1600,step:1.8,r:3.4},
  {k:'sun',n:'Sun',s:.42,c:'#f2c14e',len:366,step:1.2,r:6},
  {k:'mars',n:'Mars',s:.50,c:'#e2694c',len:3300,step:3.6,r:3.4},
  {k:'jupiter',n:'Jupiter',s:.66,c:'#efd8a2',len:2600,step:3,r:3.8},
  {k:'saturn',n:'Saturn',s:.78,c:'#a9b9da',len:5500,step:6,r:3.2}];
const GREEK=['ΚΡΙΟΣ','ΤΑΥΡΟΣ','ΔΙΔΥΜΟΙ','ΚΑΡΚΙΝΟΣ','ΛΕΩΝ','ΠΑΡΘΕΝΟΣ','ΧΗΛΑΙ','ΣΚΟΡΠΙΟΣ','ΤΟΞΟΤΗΣ','ΑΙΓΟΚΕΡΩΣ','ΥΔΡΟΧΟΟΣ','ΙΧΘΥΕΣ'];
const LATIN=['ARIES','TAVRVS','GEMINI','CANCER','LEO','VIRGO','LIBRA','SCORPIVS','SAGITTARIVS','CAPRICORNVS','AQVARIVS','PISCES'];
const SIGN_EN=['Aries','Taurus','Gemini','Cancer','Leo','Virgo','the Claws (Libra)','Scorpius','Sagittarius','Capricorn','Aquarius','Pisces'];
const EGMONTHS=['Thoth','Phaophi','Athyr','Choiak','Tybi','Mechir','Phamenoth','Pharmouthi','Pachon','Payni','Epiphi','Mesore'];
const signOf=l=>{const x=((l%360)+360)%360,i=Math.floor(x/30);return `${SIGN_EN[i]} ${Math.round(x-i*30)}°`};

/* ===================== COPERNICUS (and, rearranged, TYCHO) ===================== */
const YR=365.25;
const CO=[
  {k:'mercury',n:'Mercury',s:.24,a:.376,P:80,lab:'Mercurius tenet, octuaginta dierum spacio circumcurrens',per:'80 days'},
  {k:'venus',n:'Venus',s:.335,a:.719,P:YR*9/12,lab:'Venus nono mense reducitur',per:'nine months'},
  {k:'earth',n:'Earth',s:.43,a:1,P:YR,lab:'Quartum in ordine annua revolutio locum obtinet',per:'one year'},
  {k:'mars',n:'Mars',s:.525,a:1.52,P:2*YR,lab:'Mars, qui biennio circuit',per:'two years'},
  {k:'jupiter',n:'Jupiter',s:.62,a:5.22,P:12*YR,lab:'Iupiter duodecennali revolutione mobilis',per:'twelve years'},
  {k:'saturn',n:'Saturn',s:.715,a:9.17,P:30*YR,lab:'Saturnus, qui XXX. anno suum complet circuitum',per:'thirty years'}];
const coBy=k=>CO.find(x=>x.k===k);
const MOON_SID=360/MOON.lon;
const COP_JD=julianToJD(1543,5,24),TYC_JD=julianToJD(1588,1,1);
const ST={copernicus:startLons(COP_JD),tycho:startLons(TYC_JD)};
const cirLon=(e,k,d)=>(ST[e][k]+360*d/coBy(k).P)*D2R;
function tycGeo(k,d){if(k==='sun'||OPT.tride)return cirGeo('tycho',k,d);const c=coBy(k),p=u(cirLon('tycho',k,d));return[c.a*p[0],c.a*p[1]]}
const cirMoon=(e,d)=>(ST[e].moon+360*d/MOON_SID)*D2R;
function cirGeo(e,k,d){const E=u(cirLon(e,'earth',d));if(k==='sun')return[-E[0],-E[1]];const c=coBy(k),p=u(cirLon(e,k,d));return[c.a*p[0]-E[0],c.a*p[1]-E[1]]}
const COL={mercury:'#5a6b55',venus:'#7a2f1d',earth:'#2f4a6b',mars:'#a3412a',jupiter:'#6b5530',saturn:'#3f4658',sun:'#b58a1e'};
const TCOL={sun:'#f0c35a',mercury:'#b9c9b4',venus:'#efe0b4',mars:'#e07a55',jupiter:'#e8cf98',saturn:'#a9b8c9',moon:'#dfe6f0'};
const KCOL={sun:'#f0c35a',mercury:'#b9c9b4',venus:'#efe0b4',earth:'#8fb6d9',mars:'#e0694a',jupiter:'#e8cf98',saturn:'#a9b8c9'};

/* ===================== KEPLER ===================== */
const KEP_JD=gregToJD(1609,1,1);
const KS=startLons(KEP_JD);
const EARTH_PERI=(102.937+0.3232*((KEP_JD-2451545)/36525))+50.29/3600*((KEP_JD-2451545)/365.25); // modern, equinox of date (disclosed)
const KP=[ // 1619 table: distance, period (days); Mars & Earth ellipses from Astronomia Nova / Rudolphine
  {k:'mercury',n:'Mercury',a:.388,P:87+58/60,e:0},
  {k:'venus',n:'Venus',a:.724,P:224+42/60,e:0},
  {k:'earth',n:'Earth',a:1,P:365+15/60,e:.018,peri:EARTH_PERI},
  {k:'mars',n:'Mars',a:(166510+138173)/200000,P:686+59/60,e:(166510-138173)/(166510+138173),peri:148+59/60+54/3600+180,a1619:1.524},
  {k:'jupiter',n:'Jupiter',a:5.2,P:4332+37/60,e:0},
  {k:'saturn',n:'Saturn',a:9.51,P:10759+12/60,e:0}];
const kpBy=k=>KP.find(x=>x.k===k);
function kepler(k,d){ // heliocentric [x,y] in Earth–Sun units
  const o=kpBy(k),L=(KS[k]+360*d/o.P)*D2R;
  if(!o.e||!OPT.kell)return[o.a*Math.cos(L),o.a*Math.sin(L)];
  const w=o.peri*D2R,M=L-w;
  if(!OPT.kspd){const r=o.a*(1-o.e*o.e)/(1+o.e*Math.cos(M));return[r*Math.cos(L),r*Math.sin(L)]}let E=M;for(let i=0;i<8;i++)E=E-(E-o.e*Math.sin(E)-M)/(1-o.e*Math.cos(E));
  const nu=2*Math.atan2(Math.sqrt(1+o.e)*Math.sin(E/2),Math.sqrt(1-o.e)*Math.cos(E/2)),r=o.a*(1-o.e*Math.cos(E));
  return[r*Math.cos(nu+w),r*Math.sin(nu+w)];
}
function kepGeo(k,d){const E=kepler('earth',d);if(k==='sun')return[-E[0],-E[1]];const p=kepler(k,d);return[p[0]-E[0],p[1]-E[1]]}

/* ===================== eras ===================== */
const SPEEDS=[15,30,90,240]; // days per second: slow, normal, fast, and the 1580-1596 redraw
const ERAS={
  ptolemy:{eyebrow:'Almagest · Alexandria, c. AD 150',title:'Ptolemy',start:885*365,
    min:julianToJD(120,1,1)-NAB_JD,max:julianToJD(160,1,1)-NAB_JD,ticks:['AD 120','AD 160'],trail0:2200,
    gloss:'Earth at rest in the middle, every planet riding a small circle on a larger one. Every number here is his own.'},
  copernicus:{eyebrow:'De revolutionibus · 1543',title:'Copernicus',start:0,
    min:0,max:julianToJD(1603,5,24)-COP_JD,ticks:['1543','1603'],trail0:600,
    gloss:'The Sun in the middle and Earth just one of the planets, each on a single simple circle.'},
  tycho:{eyebrow:'De mundi aetherei recentioribus phaenomenis · Uraniborg, 1588',title:'Tycho Brahe',start:0,
    min:julianToJD(1572,1,1)-TYC_JD,max:julianToJD(1601,10,24)-TYC_JD,ticks:['1572','1601'],trail0:900,
    gloss:'Earth still at the center. The Sun and Moon circle it, and the other planets circle the Sun.'},
  kepler:{eyebrow:'Astronomia Nova · 1609',title:'Kepler',start:0,
    min:gregToJD(1580,1,1)-KEP_JD,max:gregToJD(1640,1,1)-KEP_JD,ticks:['1580','1640'],trail0:900,
    gloss:'Mars on an ellipse with the Sun at one focus, faster near the Sun and slower far from it.'}
};
const ORDER=['ptolemy','copernicus','tycho','kepler'];

/* ===================== state ===================== */
let era='ptolemy',t=0,trailFrom=0,playing=true,si=reduce?0:1,cview='sun',scale='whole',focus=null,dragging=false;
const KOPT={areas:true,focus:true};
const trailOn={};
let W=0,H=0,dpr=1,cx=0,cy=0,R=0,strip={x:0,y:0,w:0,h:0},paper=null,hits=[];
const tools=document.getElementById('tools'),openT=document.getElementById('open-tools'),fc=document.getElementById('focuscard'),tip=document.getElementById('tip');
const wide=()=>innerWidth>=1100;

function layout(){
  dpr=Math.min(devicePixelRatio||1,2);W=innerWidth;H=innerHeight;
  cv.width=W*dpr;cv.height=H*dpr;ctx.setTransform(dpr,0,0,dpr,0,0);
  const narrow=W<640,head=document.querySelector('.top').getBoundingClientRect().bottom;
  const top=narrow?head+4:40,bottom=narrow?118:74,sh=narrow?54:62,gap=14;
  const left=(wide()&&!tools.hidden)?tools.getBoundingClientRect().right+8:0;
  const hudTop=document.querySelector('.hud.bottom').getBoundingClientRect().top;document.documentElement.style.setProperty('--hudh',(H-hudTop+6)+'px');
  if(wide()){const tt=head+10;tools.style.top=tt+'px';tools.style.maxHeight=(H-tt-bottom-8)+'px'}else{tools.style.top='';tools.style.maxHeight=''}
  const availH=H-top-bottom-sh-gap*2,availW=W-left;
  R=Math.max(80,Math.min((availW-32)/2,availH/2));
  cx=left+availW/2;cy=top+gap+R+Math.max(0,(availH-2*R)/2);
  const sw=Math.min(availW-32,Math.max(2*R,520));
  strip={x:left+(availW-sw)/2,w:sw,h:sh,y:H-bottom-sh};
  paper=makePaper();
  if(focus)placeCard();
}
function makePaper(){
  const c=document.createElement('canvas');c.width=Math.ceil(W*dpr);c.height=Math.ceil(H*dpr);
  const g=c.getContext('2d'),img=g.createImageData(c.width,c.height),d=img.data;
  for(let i=0;i<d.length;i+=4){const n=Math.random();d[i]=43;d[i+1]=34;d[i+2]=23;d[i+3]=n>.997?60:n*14}
  g.putImageData(img,0,0);return c;
}

/* ===================== drawing helpers ===================== */
const scr=(v,k)=>[cx+v[0]*k,cy-v[1]*k];
function ring(r,style,w,dash,x=cx,y=cy){ctx.beginPath();ctx.arc(x,y,r,0,TAU);ctx.strokeStyle=style;ctx.lineWidth=w;ctx.setLineDash(dash||[]);ctx.stroke();ctx.setLineDash([])}
function arcText(text,r,center,font,color,track=0,halo=null){
  ctx.save();ctx.font=font;ctx.fillStyle=color;ctx.textAlign='center';ctx.textBaseline='middle';
  if(halo){ctx.strokeStyle=halo;ctx.lineWidth=3.2;ctx.lineJoin='round'}
  const ch=[...text],ws=ch.map(c=>ctx.measureText(c).width+track),total=ws.reduce((a,b)=>a+b,0);
  let th=center+total/2/r;
  for(let i=0;i<ch.length;i++){const a=th-ws[i]/2/r;ctx.save();ctx.translate(cx+r*Math.cos(a),cy-r*Math.sin(a));ctx.rotate(Math.PI/2-a);if(halo)ctx.strokeText(ch[i],0,0);ctx.fillText(ch[i],0,0);ctx.restore();th-=ws[i]/r}
  ctx.restore();
}
function trail(fn,len,step,color,widths,from,dim=1){
  const t1=Math.floor(t/step)*step,t0=Math.max(t-len,from);if(t1<=t0)return;
  const pts=[];for(let tt=Math.ceil(t0/step)*step;tt<=t1;tt+=step)pts.push(fn(tt));pts.push(fn(t));
  const bands=10,n=pts.length;if(n<2)return;
  for(let b=0;b<bands;b++){
    const i0=Math.floor(b*(n-1)/bands),i1=Math.floor((b+1)*(n-1)/bands);if(i1<=i0)continue;const f=(b+1)/bands;
    for(const[w,a]of widths){ctx.beginPath();ctx.moveTo(...pts[i0]);for(let i=i0+1;i<=i1;i++)ctx.lineTo(...pts[i]);
      ctx.strokeStyle=color;ctx.globalAlpha=a*f*f*dim;ctx.lineWidth=w;ctx.stroke()}
  }
  ctx.globalAlpha=1;
}
const dimFor=k=>focus&&focus!==k?.16:1;
const calm=k=>focus?1:(k==='mars'?1:.5),short=(k,l)=>k==='mars'?l:l*.6;
function glowDot(x,y,r,c,k,label,labelColor){
  const dm=dimFor(k),hi=focus===k;
  const gl=ctx.createRadialGradient(x,y,0,x,y,r*4);gl.addColorStop(0,c);gl.addColorStop(1,'rgba(0,0,0,0)');
  ctx.globalCompositeOperation='lighter';ctx.globalAlpha=.5*dm;ctx.fillStyle=gl;ctx.beginPath();ctx.arc(x,y,r*4,0,TAU);ctx.fill();ctx.globalCompositeOperation='source-over';
  ctx.globalAlpha=dm;ctx.fillStyle=c;ctx.beginPath();ctx.arc(x,y,r,0,TAU);ctx.fill();
  if(hi){ctx.beginPath();ctx.arc(x,y,r+6,0,TAU);ctx.strokeStyle=labelColor;ctx.lineWidth=1;ctx.stroke();
    ctx.font=`${Math.max(11,R*.03)}px "IM Fell English SC", Georgia, serif`;ctx.fillStyle=labelColor;ctx.textAlign='left';ctx.textBaseline='middle';ctx.fillText(label,x+r+10,y)}
  ctx.globalAlpha=1;hits.push({k,x,y});
}
function sunRays(x,y,r,c,dm=1){ctx.globalAlpha=dm;for(let i=0;i<16;i++){const a=i*TAU/16,l=i%2?2.1:2.7;ctx.beginPath();ctx.moveTo(x+Math.cos(a)*r*1.4,y+Math.sin(a)*r*1.4);ctx.lineTo(x+Math.cos(a)*r*l,y+Math.sin(a)*r*l);ctx.strokeStyle=c;ctx.lineWidth=1;ctx.stroke()}ctx.globalAlpha=1}
function zodiacRing(names,font,ink,line,inner,degTicks){
  ring(R,ink,1.3);ring(R*inner,ink,1);
  for(let i=0;i<12;i++){const a=i*30*D2R;ctx.beginPath();ctx.moveTo(cx+R*inner*Math.cos(a),cy-R*inner*Math.sin(a));ctx.lineTo(cx+R*Math.cos(a),cy-R*Math.sin(a));ctx.strokeStyle=ink;ctx.lineWidth=.8;ctx.stroke()}
  const n=degTicks?360:72;
  for(let i=0;i<n;i++){const a=i*(360/n)*D2R,l=degTicks?(i%10===0?.97:i%5===0?.978:.988):.985;ctx.beginPath();ctx.moveTo(cx+R*l*Math.cos(a),cy-R*l*Math.sin(a));ctx.lineTo(cx+R*Math.cos(a),cy-R*Math.sin(a));ctx.strokeStyle=line;ctx.lineWidth=degTicks?.5:.6;ctx.stroke()}
  const fs=Math.max(8,R*.031);
  names.forEach((z,i)=>arcText(z,R*(inner+(degTicks?.97:1))/2,(i*30+15)*D2R,`${fs}px ${font}`,ink,fs*.14));
}

/* ===================== Ptolemy ===================== */
const stars=[];for(let i=0;i<260;i++)stars.push([Math.random(),Math.random(),Math.random()]);
function starfield(rgb){for(const[x,y,z]of stars){const tw=.35+.35*Math.sin(t*.05+z*40);ctx.fillStyle=`rgba(${rgb},${tw*z})`;const s=z>.85?1.6:1;ctx.fillRect(x*W,y*H,s,s)}}
function drawPtolemy(){
  const g=ctx.createRadialGradient(cx,cy,R*.1,cx,cy,Math.max(W,H)*.75);
  g.addColorStop(0,'#16306e');g.addColorStop(.55,'#0e1d47');g.addColorStop(1,'#070f27');
  ctx.fillStyle=g;ctx.fillRect(0,0,W,H);starfield('233,210,150');
  const gold='#d9a94a',goldS='rgba(217,169,74,';
  ctx.fillStyle='rgba(7,15,39,.55)';ctx.beginPath();ctx.arc(cx,cy,R,0,TAU);ctx.arc(cx,cy,R*.93,0,TAU,true);ctx.fill();
  ring(R*1.018,goldS+'.5)',.6);
  zodiacRing(GREEK,'"GFS Didot", Georgia, serif','#e9d9a6',goldS+'.6)',.93,false);
  const eg=ctx.createRadialGradient(cx-R*.012,cy-R*.012,1,cx,cy,R*.05);eg.addColorStop(0,'#7aa0b8');eg.addColorStop(1,'#2c4f5e');
  ctx.fillStyle=eg;ctx.beginPath();ctx.arc(cx,cy,Math.max(4,R*.03),0,TAU);ctx.fill();ctx.strokeStyle=gold;ctx.lineWidth=.8;ctx.stroke();
  ctx.globalCompositeOperation='lighter';
  for(const p of PT){if(!trailOn[p.k])continue;const k=p.s*R/60;trail(tt=>scr(ptolemy(p.k,tt).p,k),short(p.k,p.len),p.step,p.c,[[4,.10],[1.2,.75]],trailFrom,dimFor(p.k)*calm(p.k))}
  ctx.globalCompositeOperation='source-over';
  hits=[];
  for(const p of PT){
    const k=p.s*R/60,m=ptolemy(p.k,t),[px,py]=scr(m.p,k),dm=dimFor(p.k),hi=focus===p.k;
    ctx.globalAlpha=dm;
    if(hi)ring(m.R*k,goldS+'.5)',1,[2,5],...scr(m.D,k)); // deferent shown only for the body being studied
    if(hi&&(m.D[0]||m.D[1])){const[dx,dy]=scr(m.D,k);ctx.fillStyle=gold;ctx.beginPath();ctx.arc(dx,dy,2,0,TAU);ctx.fill()}
    if(m.K){const[kx,ky]=scr(m.K,k);
      if(m.r>0){ctx.beginPath();ctx.arc(kx,ky,m.r*k,0,TAU);ctx.strokeStyle=goldS+(hi?'.85)':'.2)');ctx.lineWidth=hi?1.1:.7;ctx.stroke()}
      if(hi&&m.Q&&OPT.equ){const[qx,qy]=scr(m.Q,k);ctx.beginPath();ctx.moveTo(qx,qy);ctx.lineTo(kx,ky);ctx.strokeStyle=goldS+(hi?'.6)':'.22)');ctx.lineWidth=.6;ctx.stroke();
        const s=hi?3.5:2.5;ctx.strokeStyle=goldS+'.8)';ctx.lineWidth=.8;ctx.beginPath();ctx.moveTo(qx-s,qy-s);ctx.lineTo(qx+s,qy+s);ctx.moveTo(qx+s,qy-s);ctx.lineTo(qx-s,qy+s);ctx.stroke()}
      if(hi&&m.r>0){ctx.beginPath();ctx.moveTo(kx,ky);ctx.lineTo(px,py);ctx.strokeStyle=goldS+'.35)';ctx.lineWidth=.6;ctx.stroke()}
      if(hi){ctx.fillStyle=gold;ctx.beginPath();ctx.arc(kx,ky,1.4,0,TAU);ctx.fill()}}
    ctx.globalAlpha=1;
    glowDot(px,py,p.r,p.c,p.k,p.n,'#f3e3b0');
    if(p.k==='sun')sunRays(px,py,p.r,p.c,dm);
  }
}

/* ===================== Copernicus ===================== */
function paperBg(){
  ctx.fillStyle='#ece2c9';ctx.fillRect(0,0,W,H);
  const vg=ctx.createRadialGradient(cx,cy,R*.6,cx,cy,Math.max(W,H)*.8);vg.addColorStop(0,'rgba(120,90,40,0)');vg.addColorStop(1,'rgba(120,90,40,.22)');
  ctx.fillStyle=vg;ctx.fillRect(0,0,W,H);if(paper)ctx.drawImage(paper,0,0,W,H);
}
function starBand(inner){
  const ink='#2b2217',inkS='rgba(43,34,23,';
  ctx.save();ctx.beginPath();ctx.arc(cx,cy,R*.98,0,TAU);ctx.arc(cx,cy,R*inner,0,TAU,true);ctx.clip();
  ctx.strokeStyle=inkS+'.22)';ctx.lineWidth=.7;for(let x=-R;x<R*2;x+=4){ctx.beginPath();ctx.moveTo(cx-R+x,cy-R);ctx.lineTo(cx-R+x-R*.6,cy+R);ctx.stroke()}
  ctx.restore();
  ctx.fillStyle='rgba(236,226,201,.92)';ctx.beginPath();ctx.arc(cx,cy,R*.95,0,TAU);ctx.arc(cx,cy,R*(inner+.03),0,TAU,true);ctx.fill();
  ring(R*.98,ink,1.6);ring(R*inner,ink,1.1);
  const fs=Math.max(8,R*.036);
  arcText('Stellarum fixarum sphaera immobilis',R*(inner+.98)/2,Math.PI/2,`italic ${fs*1.05}px "IM Fell English", Georgia, serif`,ink,.4);
}
function engravedSun(x,y,sr,dm=1){
  const ink='#2b2217';ctx.globalAlpha=dm;
  ctx.fillStyle='#ece2c9';ctx.beginPath();ctx.arc(x,y,sr*2.2,0,TAU);ctx.fill();
  for(let i=0;i<32;i++){const a=i*TAU/32,l=i%2?1.6:2.1;ctx.beginPath();ctx.moveTo(x+Math.cos(a)*sr*1.15,y+Math.sin(a)*sr*1.15);ctx.lineTo(x+Math.cos(a)*sr*l,y+Math.sin(a)*sr*l);ctx.strokeStyle=ink;ctx.lineWidth=i%2?.7:1.1;ctx.stroke()}
  ctx.beginPath();ctx.arc(x,y,sr,0,TAU);ctx.fillStyle='#e9c46a';ctx.fill();ctx.strokeStyle=ink;ctx.lineWidth=1.2;ctx.stroke();
  ctx.fillStyle=ink;ctx.font=`${Math.max(9,sr*.8)}px "IM Fell English SC", Georgia, serif`;ctx.textAlign='center';ctx.textBaseline='middle';ctx.fillText('Sol',x,y+1);ctx.globalAlpha=1;
}
function inkBody(x,y,r,k,label){
  const ink='#2b2217',dm=dimFor(k),hi=focus===k;ctx.globalAlpha=dm;
  ctx.fillStyle='#ece2c9';ctx.beginPath();ctx.arc(x,y,r+2,0,TAU);ctx.fill();
  ctx.fillStyle=k==='mars'?'#7a2f1d':ink;ctx.beginPath();ctx.arc(x,y,r,0,TAU);ctx.fill();
  if(hi){ctx.beginPath();ctx.arc(x,y,r+6,0,TAU);ctx.strokeStyle='#7a2f1d';ctx.lineWidth=1;ctx.stroke();
    ctx.font=`${Math.max(11,R*.03)}px "IM Fell English SC", Georgia, serif`;ctx.fillStyle='#7a2f1d';ctx.textAlign='left';ctx.textBaseline='middle';ctx.fillText(label,x+r+10,y)}
  ctx.globalAlpha=1;hits.push({k,x,y});
}
function drawCopernicus(){
  paperBg();hits=[];
  const ink='#2b2217',inkS='rgba(43,34,23,',fs=Math.max(8,R*.036);
  if(cview==='earth')return drawCopEarth();
  starBand(.81);
  if(trailOn.venus&&trailOn.earth){const e=coBy('earth'),v=coBy('venus'),len=1100,step=9,t0=Math.max(trailFrom,t-len);
    ctx.strokeStyle='#7a2f1d';ctx.lineWidth=.6;const dm=focus&&focus!=='venus'&&focus!=='earth'?.25:1;
    for(let tt=Math.ceil(t0/step)*step;tt<=t;tt+=step){const f=(tt-(t-len))/len;ctx.globalAlpha=.13*Math.max(.15,f)*dm;
      const a=u(cirLon('copernicus','venus',tt)),b=u(cirLon('copernicus','earth',tt));ctx.beginPath();ctx.moveTo(cx+a[0]*R*v.s,cy-a[1]*R*v.s);ctx.lineTo(cx+b[0]*R*e.s,cy-b[1]*R*e.s);ctx.stroke()}
    ctx.globalAlpha=1}
  CO.forEach(c=>{const hi=focus===c.k;ctx.globalAlpha=focus&&!hi?.45:1;ring(R*c.s,ink,hi?1.8:1);
    if(!(R<230&&c.s<.45))arcText(c.lab,R*(c.s-.042),Math.PI/2,`italic ${fs*(c.s<.3?.84:.97)}px "IM Fell English", Georgia, serif`,hi?'#7a2f1d':ink,.25,'rgba(236,226,201,.95)');ctx.globalAlpha=1});
  for(const c of CO){if(!trailOn[c.k])continue;const len=Math.min(c.P*.45,2400),step=len/240;
    trail(tt=>{const a=u(cirLon('copernicus',c.k,tt));return[cx+a[0]*R*c.s,cy-a[1]*R*c.s]},len,step,COL[c.k],[[3,.12],[1.4,.8]],trailFrom,dimFor(c.k))}
  engravedSun(cx,cy,R*.055,focus&&focus!=='sun'?.5:1);hits.push({k:'sun',x:cx,y:cy});
  for(const c of CO){const a=u(cirLon('copernicus',c.k,t)),x=cx+a[0]*R*c.s,y=cy-a[1]*R*c.s,r=c.k==='earth'?4.4:(c.k==='jupiter'||c.k==='saturn')?4.2:3.4;
    inkBody(x,y,r,c.k,c.n);
    if(c.k==='earth'){ctx.globalAlpha=dimFor('earth');ring(R*.045,inkS+'.6)',.7,null,x,y);const ml=u(cirMoon('copernicus',t));ctx.fillStyle=ink;ctx.beginPath();ctx.arc(x+ml[0]*R*.045,y-ml[1]*R*.045,1.6,0,TAU);ctx.fill();ctx.globalAlpha=1}}
}
function outerMarkers(geoFn,r0,ink,font){
  for(const kk of ['jupiter','saturn']){const g=geoFn(kk,t),a=Math.atan2(g[1],g[0]),dm=dimFor(kk);
    ctx.globalAlpha=dm;ctx.beginPath();ctx.moveTo(cx+Math.cos(a)*(r0-10),cy-Math.sin(a)*(r0-10));ctx.lineTo(cx+Math.cos(a)*r0,cy-Math.sin(a)*r0);ctx.strokeStyle=ink;ctx.lineWidth=1.2;ctx.stroke();
    const x=cx+Math.cos(a)*(r0-16),y=cy-Math.sin(a)*(r0-16);ctx.fillStyle=ink;ctx.beginPath();ctx.arc(x,y,3.6,0,TAU);ctx.fill();
    ctx.font=`italic ${Math.max(10,R*.028)}px ${font}`;ctx.textAlign='center';ctx.textBaseline='middle';
    ctx.fillText(kk==='jupiter'?'toward Jupiter':'toward Saturn',cx+Math.cos(a)*(r0-34),cy-Math.sin(a)*(r0-34));ctx.globalAlpha=1;hits.push({k:kk,x,y})}
}
function drawCopEarth(){
  const ink='#2b2217',inkS='rgba(43,34,23,';
  starBand(.86);
  const k=R*.82/2.52;
  for(let a=1;a<=2.5;a+=.5)ring(k*a,inkS+'.12)',.6,[1,4]);
  ctx.font=`italic ${Math.max(10,R*.03)}px "IM Fell English", Georgia, serif`;ctx.fillStyle=inkS+'.6)';ctx.textAlign='left';ctx.textBaseline='bottom';
  ctx.fillText('1',cx+k+3,cy-2);ctx.fillText('2',cx+2*k+3,cy-2);
  for(const kk of ['sun','mercury','venus','mars']){if(!trailOn[kk])continue;const P=kk==='sun'?YR:kk==='mercury'?600:kk==='venus'?1700:2200,step=P/700;
    trail(tt=>scr(cirGeo('copernicus',kk,tt),k),P,step,COL[kk],[[3,.12],[1.3,.85]],trailFrom,dimFor(kk))}
  outerMarkers((kk,d)=>cirGeo('copernicus',kk,d),R*.86,ink,'"IM Fell English", Georgia, serif');
  ctx.globalAlpha=dimFor('earth');ctx.fillStyle='#2f4a6b';ctx.beginPath();ctx.arc(cx,cy,6,0,TAU);ctx.fill();ctx.strokeStyle=ink;ctx.lineWidth=1;ctx.stroke();ctx.globalAlpha=1;hits.push({k:'earth',x:cx,y:cy});
  const[sxp,syp]=scr(cirGeo('copernicus','sun',t),k);engravedSun(sxp,syp,R*.035,dimFor('sun'));hits.push({k:'sun',x:sxp,y:syp});
  for(const kk of ['mercury','venus','mars']){const[x,y]=scr(cirGeo('copernicus',kk,t),k);inkBody(x,y,3.6,kk,coBy(kk).n)}
  ctx.font=`italic ${Math.max(10,R*.03)}px "IM Fell English", Georgia, serif`;ctx.fillStyle=inkS+'.75)';ctx.textAlign='center';ctx.textBaseline='top';
  ctx.fillText('The same motions seen from Earth, to scale (Earth to Sun = 1)',cx,cy+R*.72);
}

/* ===================== Tycho: brass on slate ===================== */
function drawTycho(){
  const g=ctx.createRadialGradient(cx,cy,R*.1,cx,cy,Math.max(W,H)*.8);g.addColorStop(0,'#1d2a2c');g.addColorStop(1,'#0a1011');
  ctx.fillStyle=g;ctx.fillRect(0,0,W,H);starfield('230,214,170');
  const brass='#c9a15a',brS='rgba(201,161,90,',fn='"IM Fell English SC", Georgia, serif';
  hits=[];
  const whole=scale==='whole',inner=whole?.9:.93;
  // narrow band of fixed stars with Tycho-fine degree scale
  ctx.fillStyle='rgba(8,14,15,.6)';ctx.beginPath();ctx.arc(cx,cy,R,0,TAU);ctx.arc(cx,cy,R*inner,0,TAU,true);ctx.fill();
  zodiacRing(LATIN,fn,'#e6d4a8',brS+'.55)',inner,true);
  const k=whole?R*.86/(1+9.17):R*.82/2.52;
  const sun=cirGeo('tycho','sun',t),S=scr(sun,k);
  // the Sun's circle around Earth, and each planet's circle carried by the Sun
  const hiS=focus==='sun';ctx.globalAlpha=focus&&!hiS?.35:1;ring(k,brS+(hiS?'.9)':'.6)'),hiS?1.4:1);ctx.globalAlpha=1;
  const bodies=whole?['mercury','venus','mars','jupiter','saturn']:['mercury','venus','mars'];
  for(const kk of bodies){const c=coBy(kk),hi=focus===kk;ctx.globalAlpha=focus&&!hi?.3:1;ring(c.a*k,brS+(hi?'.85)':kk==='mars'?'.55)':'.3)'),hi?1.3:.9,kk==='mars'?null:[3,4],OPT.tride?S[0]:cx,OPT.tride?S[1]:cy);ctx.globalAlpha=1}
  // where Mars's circle crosses the Sun's
  if(OPT.tride&&(focus==='mars'||focus===null)){
    const d=1,r=1.52,x=(d*d-r*r+1)/(2*d); // circle of radius 1 about Earth vs circle radius r about Sun (distance 1)
    const ang=Math.atan2(sun[1],sun[0]),h=Math.sqrt(Math.max(0,1-x*x));
    for(const sg of[1,-1]){const a=ang+sg*Math.atan2(h,x),p=scr([Math.cos(a),Math.sin(a)],k);ctx.strokeStyle='#e07a55';ctx.lineWidth=1;ctx.beginPath();ctx.arc(p[0],p[1],4,0,TAU);ctx.stroke()}
  }
  // trails as seen from Earth
  ctx.globalCompositeOperation='lighter';
  for(const kk of ['moon','sun',...bodies]){if(!trailOn[kk]||kk==='moon')continue;const len=kk==='sun'?366:kk==='mercury'?500:kk==='venus'?1500:kk==='mars'?2200:kk==='jupiter'?4400:11000,step=len/700;
    trail(tt=>scr(tycGeo(kk,tt),k),short(kk,len),step,TCOL[kk],[[3.5,.1],[1.1,.75]],trailFrom,dimFor(kk)*calm(kk))}
  ctx.globalCompositeOperation='source-over';
  if(!whole)outerMarkers((kk,d)=>tycGeo(kk,d),R*inner,'#e6d4a8','"IM Fell English", Georgia, serif');
  // Earth and Moon
  const er=Math.max(4,R*.022);ctx.globalAlpha=dimFor('earth');ctx.fillStyle='#4d7385';ctx.beginPath();ctx.arc(cx,cy,er,0,TAU);ctx.fill();ctx.strokeStyle=brass;ctx.lineWidth=1;ctx.stroke();
  const mr=er*2.6;ring(mr,brS+'.4)',.7);ctx.globalAlpha=1;hits.push({k:'earth',x:cx,y:cy});
  const ml=u(cirMoon('tycho',t));glowDot(cx+ml[0]*mr,cy-ml[1]*mr,2,TCOL.moon,'moon','Moon','#f3e3b0');
  glowDot(S[0],S[1],5.5,TCOL.sun,'sun','Sun','#f3e3b0');sunRays(S[0],S[1],5.5,TCOL.sun,dimFor('sun'));
  for(const kk of bodies){const p=scr(tycGeo(kk,t),k);glowDot(p[0],p[1],kk==='jupiter'||kk==='saturn'?3.8:3.2,TCOL[kk],kk,coBy(kk).n,'#f3e3b0')}
  ctx.font=`italic ${Math.max(10,R*.028)}px "IM Fell English", Georgia, serif`;ctx.fillStyle='rgba(230,214,168,.7)';ctx.textAlign='center';ctx.textBaseline='top';
  ctx.fillText(whole?'Whole system, to scale with Copernicus’s proportions':'Inner planets, to scale (Earth to Sun = 1)',cx,cy+R*(inner-.1));
}

/* ===================== Kepler: ink on dark paper ===================== */
function drawKepler(){
  ctx.fillStyle='#17120e';ctx.fillRect(0,0,W,H);
  const vg=ctx.createRadialGradient(cx,cy,R*.3,cx,cy,Math.max(W,H)*.8);vg.addColorStop(0,'rgba(60,44,30,.35)');vg.addColorStop(1,'rgba(0,0,0,.4)');ctx.fillStyle=vg;ctx.fillRect(0,0,W,H);
  starfield('239,227,200');
  const cream='#efe3c8',crS='rgba(239,227,200,',red='#d0694a',fn='"IM Fell English SC", Georgia, serif';
  hits=[];
  const whole=scale==='whole',earthC=cview==='earth';
  ring(R,crS+'.5)',1);ring(R*.94,crS+'.25)',.6);
  for(let i=0;i<12;i++){const fs=Math.max(8,R*.028);arcText(LATIN[i],R*.97,(i*30+15)*D2R,`${fs}px ${fn}`,crS+'.55)',fs*.12)}
  const maxd=earthC?(whole?10.5:2.7):(whole?10.1:1.7);const k=R*.9/maxd;
  const pos=earthC?kepGeo:kepler,list=whole?KP.map(o=>o.k):['mercury','venus','earth','mars'];
  if(!earthC){
    // orbits: ellipses for Earth and Mars, circles for the rest (disclosed)
    for(const kk of list){const o=kpBy(kk),hi=focus===kk;ctx.globalAlpha=focus&&!hi?.3:1;
      const ee=OPT.kell?o.e:0,b=o.a*Math.sqrt(1-ee*ee),w=(o.peri||0)*D2R,C=[-o.a*ee*Math.cos(w),-o.a*ee*Math.sin(w)],[ex,ey]=scr(C,k);
      ctx.beginPath();ctx.ellipse(ex,ey,o.a*k,b*k,-w,0,TAU);ctx.strokeStyle=o.e?crS+(hi?'.95)':'.7)'):crS+(hi?'.7)':'.28)');ctx.lineWidth=o.e?1.1:.8;ctx.setLineDash(o.e?[]:[2,4]);ctx.stroke();ctx.setLineDash([]);
      if(o.e&&OPT.kell&&KOPT.focus){const F=scr([-2*o.a*o.e*Math.cos(w),-2*o.a*o.e*Math.sin(w)],k);ctx.strokeStyle=kk==='mars'?red:crS+'.7)';ctx.lineWidth=1;ctx.beginPath();ctx.arc(F[0],F[1],3,0,TAU);ctx.stroke();
        if(kk==='mars'){ctx.setLineDash([2,3]);ctx.beginPath();const ap=scr([o.a*(1+o.e)*Math.cos(w+Math.PI),o.a*(1+o.e)*Math.sin(w+Math.PI)],k),pe=scr([o.a*(1-o.e)*Math.cos(w),o.a*(1-o.e)*Math.sin(w)],k);ctx.moveTo(...ap);ctx.lineTo(...pe);ctx.strokeStyle=crS+'.3)';ctx.stroke();ctx.setLineDash([]);
          ctx.font=`italic ${Math.max(10,R*.026)}px "IM Fell English", Georgia, serif`;ctx.fillStyle=crS+'.7)';ctx.textAlign='center';ctx.textBaseline='bottom';ctx.fillText('empty focus',F[0],F[1]-6)}}
      ctx.globalAlpha=1}
    // second law: equal areas in equal times for Mars
    if(KOPT.areas){const o=kpBy('mars'),dt=o.P/12;
      for(let j=0;j<12;j++){const ta=t-(j+1)*dt,tb=t-j*dt;ctx.beginPath();ctx.moveTo(cx,cy);for(let s=0;s<=24;s++){const p=scr(kepler('mars',ta+(tb-ta)*s/24),k);ctx.lineTo(...p)}ctx.closePath();
        ctx.fillStyle=j%2?'rgba(208,105,74,.04)':'rgba(208,105,74,.10)';ctx.globalAlpha=focus&&focus!=='mars'?.3:1;ctx.fill();ctx.strokeStyle='rgba(208,105,74,.18)';ctx.lineWidth=.5;ctx.stroke();ctx.globalAlpha=1}}
  }else{for(let a=1;a<=(whole?10:2.5);a+=whole?2:.5)ring(k*a,crS+'.1)',.6,[1,4])}
  ctx.globalCompositeOperation='lighter';
  for(const kk of [...(earthC?['sun']:[]),...list]){if(!trailOn[kk]||(earthC&&kk==='earth'))continue;const o=kpBy(kk);
    const len=earthC?(kk==='sun'?366:kk==='mercury'?500:kk==='venus'?1500:kk==='mars'?(pretzelMode?6400:2200):kk==='jupiter'?4400:11000):Math.min(o.P*.6,3000),step=len/700;
    trail(tt=>scr(pos(kk,tt),k),len,step,KCOL[kk],[[3.5,.1],[1.1,.8]],trailFrom,dimFor(kk))}
  ctx.globalCompositeOperation='source-over';
  if(earthC){ctx.globalAlpha=dimFor('earth');ctx.fillStyle=KCOL.earth;ctx.beginPath();ctx.arc(cx,cy,5,0,TAU);ctx.fill();ctx.globalAlpha=1;hits.push({k:'earth',x:cx,y:cy});
    const s=scr(kepGeo('sun',t),k);glowDot(s[0],s[1],5.5,KCOL.sun,'sun','Sun',cream);sunRays(s[0],s[1],5.5,KCOL.sun,dimFor('sun'))}
  else{glowDot(cx,cy,6,KCOL.sun,'sun','Sun',cream);sunRays(cx,cy,6,KCOL.sun,dimFor('sun'))}
  for(const kk of list){if(earthC&&kk==='earth')continue;const p=scr(pos(kk,t),k);
    if(!earthC&&kk==='mars'&&KOPT.areas){ctx.beginPath();ctx.moveTo(cx,cy);ctx.lineTo(...p);ctx.strokeStyle=red;ctx.lineWidth=1;ctx.stroke()}
    glowDot(p[0],p[1],kk==='jupiter'||kk==='saturn'?3.8:3.2,KCOL[kk],kk,kpBy(kk).n,cream)}
  ctx.font=`italic ${Math.max(10,R*.028)}px "IM Fell English", Georgia, serif`;ctx.fillStyle=crS+'.7)';ctx.textAlign='center';ctx.textBaseline='top';
  ctx.fillText((earthC?'Seen from Earth':'Around the Sun')+', to scale (Earth to Sun = 1)',cx,cy+R*.82);
}

/* ===================== Mars as seen from Earth ===================== */
function marsLon(d){
  let g;if(era==='copernicus')g=cirGeo('copernicus','mars',d);else if(era==='tycho')g=tycGeo('mars',d);else if(era==='kepler')g=kepGeo('mars',d);else g=ptolemy('mars',d).p;
  return Math.atan2(g[1],g[0]);
}
const LATSIGNS=['Ari','Tau','Gem','Cnc','Leo','Vir','Lib','Sco','Sgr','Cap','Aqr','Psc'];
const GRKSHORT=['ΚΡΙ','ΤΑΥ','ΔΙΔ','ΚΑΡ','ΛΕΩ','ΠΑΡ','ΧΗΛ','ΣΚΟ','ΤΟΞ','ΑΙΓ','ΥΔΡ','ΙΧΘ'];
const STRIP={ptolemy:['#e9d9a6','#e2694c','rgba(217,169,74,.3)'],copernicus:['#2b2217','#7a2f1d','rgba(43,34,23,.28)'],tycho:['#e6d4a8','#e07a55','rgba(201,161,90,.3)'],kepler:['#efe3c8','#d0694a','rgba(239,227,200,.25)']};
function drawStrip(){
  const{x,y,w,h}=strip,[ink,acc,faint]=STRIP[era];
  ctx.strokeStyle=faint;ctx.lineWidth=.8;ctx.strokeRect(x+.5,y+.5,w-1,h-1);
  const fs=Math.max(8,Math.min(11,w/60));
  ctx.font=`${fs}px "IM Fell English SC", Georgia, serif`;ctx.textBaseline='bottom';ctx.textAlign='left';ctx.fillStyle=ink;
  const lbl='Mars as seen from Earth'+(era==='copernicus'||pure()?'':' (modified model)'),lblW=ctx.measureText(lbl).width;
  ctx.globalAlpha=.75;ctx.fillText(lbl,x,y-4);ctx.globalAlpha=1;
  ctx.textAlign='center';ctx.textBaseline='top';ctx.globalAlpha=.55;
  ctx.font=era==='ptolemy'?`${fs}px "GFS Didot", Georgia, serif`:`${fs}px "IM Fell English SC", Georgia, serif`;
  for(let i=0;i<12;i++){ctx.fillText((era==='ptolemy'?GRKSHORT:LATSIGNS)[i],x+w*(i+.5)/12,y+h+3);
    if(i){ctx.beginPath();ctx.moveTo(x+w*i/12,y);ctx.lineTo(x+w*i/12,y+4);ctx.moveTo(x+w*i/12,y+h);ctx.lineTo(x+w*i/12,y+h-4);ctx.strokeStyle=faint;ctx.stroke()}}
  ctx.globalAlpha=1;
  const span=1170,step=2,X=l=>x+w*(((l/TAU)%1+1)%1),t0=Math.max(t-span,trailFrom);
  ctx.save();ctx.beginPath();ctx.rect(x,y,w,h);ctx.clip();
  let prev=null;ctx.lineWidth=1.3;ctx.strokeStyle=acc;
  for(let tt=Math.ceil(t0/step)*step;tt<=t;tt+=step){const px=X(marsLon(tt)),py=y+4+(t-tt)/span*(h-8);
    if(prev&&Math.abs(px-prev[0])<w/2){ctx.globalAlpha=1-(t-tt)/span;ctx.beginPath();ctx.moveTo(...prev);ctx.lineTo(px,py);ctx.stroke()}prev=[px,py]}
  ctx.globalAlpha=1;
  const nx=X(marsLon(t)),dl=((marsLon(t+1)-marsLon(t)+3*Math.PI)%TAU)-Math.PI;
  ctx.fillStyle=acc;ctx.beginPath();ctx.arc(nx,y+4,3.4,0,TAU);ctx.fill();ctx.restore();
  if(dl<0){ctx.font=`italic ${fs+1}px "IM Fell English", Georgia, serif`;ctx.fillStyle=acc;const right=nx>x+w-80;ctx.textAlign=right?'right':'left';ctx.textBaseline='bottom';ctx.fillText('retrograde',right?nx-6:Math.max(nx+6,x+lblW+14),y-4)}
}

/* ===================== date ===================== */
const yearEl=document.getElementById('year');let lastDay=null;
function dateLabel(){
  const day=Math.floor(t+.5);if(day===lastDay)return;lastDay=day;
  if(era==='ptolemy'){const yr=Math.floor(day/365)+1,doy=((day%365)+365)%365,mo=Math.floor(doy/30);
    const md=mo<12?`${EGMONTHS[mo]} ${doy%30+1}`:`epagomenal day ${doy-359}`;
    yearEl.innerHTML=`Year ${yr} of Nabonassar<small>${md} · ${calDate(NAB_JD+t)}</small>`;
  }else if(era==='kepler'&&pretzelMode)yearEl.innerHTML=`${calDate(KEP_JD+t,true,false).replace(/^.*\s(\d{4})$/,'$1')}<small>Mars as seen from Earth</small>`;
  else yearEl.innerHTML='';
}

/* ===================== info card ===================== */
const cardEl=document.getElementById('card'),focusSel=document.getElementById('focus');
function cardHTML(k){
  if(!k)return'<p class="hint">Nothing selected. The card will show the numbers behind the body you pick.</p>';
  if(era==='ptolemy'){
    if(k==='sun')return`<div class="ttl">Sun</div><div class="src">Almagest, Book III</div><ul>
      <li>Moves evenly on one circle whose center sits ${sexa(SUN.e)} parts (of 60) away from Earth, toward ${signOf(SUN.A)}.</li>
      <li>That off-center circle is why the seasons are not equal in length.</li>
      <li>Goes around once in ${(360/SUN_MM).toFixed(2)} days.</li></ul>`;
    if(k==='moon')return`<div class="ttl">Moon</div><div class="src">Almagest, Books IV–V (his second lunar model)</div><ul>
      <li>Deferent of ${sexa(MOON.R)} parts. Its center circles Earth at ${sexa(MOON.ecc)} parts, turning the opposite way.</li>
      <li>Epicycle of ${sexa(MOON.r)} parts.</li>
      <li>Returns to the same star every ${(360/MOON.lon).toFixed(2)} days and to the same phase every ${(360/MOON.elong).toFixed(2)} days.</li></ul>`;
    const o=PL[k],n=k[0].toUpperCase()+k.slice(1),ap=signOf(o.A0+t/36500);
    const lines=[`Epicycle of ${sexa(o.r)} parts on a deferent of 60.`];
    if(o.crank)lines.push(`The deferent's center turns on a small circle of ${sexa(o.e)} parts whose center is ${sexa(2*o.e)} parts from Earth. The equant is ${sexa(o.e)} parts from Earth.`);
    else lines.push(`Deferent center ${sexa(o.e)} parts from Earth, equant ${sexa(2*o.e)} parts, both toward ${ap}.`);
    if(o.lon===SUN_MM)lines.push(`Its epicycle travels with the mean Sun, once a year. It turns on its epicycle every ${(360/o.anom).toFixed(1)} days.`);
    else lines.push(`Its epicycle goes around the zodiac every ${(360/o.lon).toFixed(1)} days. It turns on its epicycle every ${(360/o.anom).toFixed(1)} days, once per loop.`);
    return`<div class="ttl">${n}</div><div class="src">Almagest, Book ${o.book}</div><ul>${lines.map(l=>`<li>${l}</li>`).join('')}</ul>`;
  }
  if(era==='copernicus'){
    if(k==='sun')return`<div class="ttl">Sun</div><div class="src">De revolutionibus I.10</div><ul><li>At rest in the middle of everything. <q>In medio vero omnium residet Sol.</q></li></ul>`;
    const c=coBy(k);
    return`<div class="ttl">${c.n}</div><div class="src">De revolutionibus I.10 and V</div><ul><li><q>${c.lab}</q></li>
      <li>Goes around the Sun in ${c.per}${k==='earth'?', carrying the Moon':''}.</li>${k!=='earth'?`<li>Distance from the Sun: ${c.a} (Earth = 1).</li>`:''}</ul>`;
  }
  if(era==='tycho'){
    if(k==='earth')return`<div class="ttl">Earth</div><div class="src">Tycho, 1588</div><ul><li>At rest in the center of everything.</li><li>Tycho reasoned that if Earth moved, nearby stars should shift against distant ones. He could not detect that parallax, so he kept Earth still.</li></ul>`;
    if(k==='moon')return`<div class="ttl">Moon</div><div class="src">Tycho, 1588</div><ul><li>Circles Earth, as in every system before him.</li><li>Its circle is enlarged here so it can be seen.</li></ul>`;
    if(k==='sun')return`<div class="ttl">Sun</div><div class="src">Tycho, 1588</div><ul><li>Circles Earth once a year.</li><li>It is also the center of the circles of Mercury, Venus, Mars, Jupiter and Saturn, carrying them along.</li></ul>`;
    const c=coBy(k);
    return`<div class="ttl">${c.n}</div><div class="src">Arrangement: Tycho, 1588 · numbers: Copernicus</div><ul><li>Circles the Sun, which in turn circles Earth.</li>
      <li>Distance from the Sun ${c.a}, period ${c.per} (Copernicus's values; Tycho never published his own).</li>
      ${k==='mars'?'<li>Its circle crosses the Sun’s circle (marked), so the two cannot both sit on solid crystal spheres.</li>':''}</ul>`;
  }
  if(k==='sun')return`<div class="ttl">Sun</div><div class="src">Astronomia Nova, 1609</div><ul><li>Sits at one focus of every orbit, not at the center.</li><li>Kepler thought a force from the Sun drives the planets, which is why they move faster when closer.</li></ul>`;
  const o=kpBy(k);
  const lines=[`Mean distance ${o.a1619??o.a} (Earth = 1) and period ${o.P.toFixed(2)} days, from his 1619 table.`,
    `Period² ÷ distance³ = ${((o.P/365.25)**2/((o.a1619??o.a)**3)).toFixed(3)} (his third law says this is the same for every planet).`];
  if(k==='mars')lines.unshift('An ellipse with the Sun at one focus: farthest 166,510, nearest 138,173 (Earth–Sun = 100,000). Eccentricity 0.093.','Its farthest point lies toward 148° 59′, Leo 29° (Rudolphine Tables).');
  if(k==='earth')lines.unshift('An ellipse with eccentricity 0.018.');
  if(!o.e)lines.push('Drawn as a circle here: Kepler’s own eccentricity for it could not be confirmed.');
  return`<div class="ttl">${o.n}</div><div class="src">${k==='mars'?'Astronomia Nova, 1609 · Harmonices Mundi, 1619':'Harmonices Mundi, 1619'}</div><ul>${lines.map(l=>`<li>${l}</li>`).join('')}</ul>`;
}
function bodiesForEra(){
  if(era==='ptolemy')return PT.map(p=>[p.k,p.n]);
  if(era==='tycho')return[['earth','Earth'],['moon','Moon'],['sun','Sun'],...CO.filter(c=>c.k!=='earth').map(c=>[c.k,c.n])];
  if(era==='kepler')return[['sun','Sun'],...KP.map(o=>[o.k,o.n])];
  return[['sun','Sun'],...CO.map(c=>[c.k,c.n])];
}
function placeCard(){ // keep the card from covering the body being studied (wide screens)
  if(!wide()){fc.style.top='';fc.style.bottom='';return}
  const topY=document.getElementById('year').getBoundingClientRect().bottom+12,h=fc.offsetHeight||220,w=fc.offsetWidth||336;
  const hb=hits.find(x=>x.k===focus),overlaps=hb&&hb.x>W-w-40&&hb.y<topY+h+30;
  if(overlaps){fc.style.top='auto';fc.style.bottom=(H-strip.y+24)+'px'}else{fc.style.top=topY+'px';fc.style.bottom='auto'}
}
function setFocus(k){focus=k||null;focusSel.value=focus||'';
  if(focus&&document.getElementById('tour').hidden){cardEl.innerHTML=cardHTML(focus);fc.hidden=false;placeCard();fc.style.animation='none';void fc.offsetWidth;fc.style.animation='';if(!wide()&&!tools.hidden){tools.hidden=true;openT.setAttribute('aria-expanded','false')}}
  else fc.hidden=true}

/* ===================== trails chips ===================== */
const chipsEl=document.getElementById('chips');
function trailBodies(){
  if(era==='ptolemy')return PT.map(p=>[p.k,p.n,p.c]);
  if(era==='copernicus'){if(cview==='earth')return[['sun','Sun',COL.sun],['mercury','Mercury',COL.mercury],['venus','Venus',COL.venus],['mars','Mars',COL.mars]];return CO.map(c=>[c.k,c.n,COL[c.k]])}
  const list=scale==='whole'?['mercury','venus','mars','jupiter','saturn']:['mercury','venus','mars'];
  if(era==='tycho')return[['sun','Sun',TCOL.sun],...list.map(k=>[k,coBy(k).n,TCOL[k]])];
  const kl=scale==='whole'?KP.map(o=>o.k):['mercury','venus','earth','mars'];
  return[...(cview==='earth'?[['sun','Sun',KCOL.sun]]:[]),...kl.filter(k=>!(cview==='earth'&&k==='earth')).map(k=>[k,kpBy(k).n,KCOL[k]])];
}
const key=k=>era+':'+k;
function buildChips(){
  chipsEl.innerHTML='';
  for(const[k,n,c]of trailBodies()){if(trailOn[key(k)]===undefined)trailOn[key(k)]=true;trailOn[k]=trailOn[key(k)];
    const b=document.createElement('button');b.id='chip-'+k;b.setAttribute('aria-pressed',String(trailOn[k]));b.innerHTML=`<i style="background:${c};color:${c}"></i>${n}`;
    b.onclick=()=>{trailOn[k]=trailOn[key(k)]=!trailOn[k];b.setAttribute('aria-pressed',String(trailOn[k]))};chipsEl.appendChild(b)}
}
document.getElementById('all-trails').onclick=()=>{for(const[k]of trailBodies())trailOn[key(k)]=true;buildChips()};
document.getElementById('no-trails').onclick=()=>{for(const[k]of trailBodies())trailOn[key(k)]=false;buildChips()};
document.getElementById('clear').onclick=()=>{trailFrom=t};

/* ===================== time ===================== */
const timeEl=document.getElementById('time'),presetsEl=document.getElementById('presets');
function jumpTo(d,pause=true,from){pretzelMode=false;t=d;trailFrom=from??(t-ERAS[era].trail0);lastDay=null;if(pause){playing=false;syncCtl()}}
function nextPass(geoLonFn,from){ // next time Mars stands opposite the Sun (Earth passing it)
  const el=dd=>{const m=geoLonFn('mars',dd),s=geoLonFn('sun',dd);return((Math.atan2(m[1],m[0])-Math.atan2(s[1],s[0]))%TAU+TAU)%TAU};
  let prev=el(from+1);for(let d=from+2;d<from+900;d+=.5){const a=el(d);if(prev>Math.PI&&a<=Math.PI&&prev-a<1)return d;prev=a}return from;
}
const PRESETS={
  ptolemy:[
    {l:'Mars opposite the Sun, as Ptolemy observed it',s:'Hadrian 15, Tybi 26/27 · 15 December AD 130',d:()=>julianToJD(130,12,15)-NAB_JD+1/24},
  ],
  copernicus:[],tycho:[],
  kepler:[
    {l:'Mars from Earth, 1580 to 1596',s:'the years of his looping figure · watch it draw',run:()=>{setView('earth');setScale('inner');for(const k of['sun','mercury','venus'])trailOn[k]=trailOn[key(k)]=false;trailOn.mars=trailOn[key('mars')]=true;buildChips();
      jumpTo(gregToJD(1580,1,1)-KEP_JD,false,gregToJD(1580,1,1)-KEP_JD);pretzelMode=true;pretzelEnd=gregToJD(1596,12,31)-KEP_JD;playing=true;si=3;syncCtl()}},
    {l:'Back to his picture',s:'the Sun at one focus',run:()=>{setView('sun');for(const[k]of trailBodies())trailOn[key(k)]=true;buildChips();playing=true;si=1;syncCtl()}}
  ]
};
let pretzelEnd=null,pretzelMode=false;
function buildTime(){
  const E=ERAS[era];timeEl.min=E.min;timeEl.max=E.max;timeEl.step=1;timeEl.value=t;
  document.getElementById('t-min').textContent=E.ticks[0];document.getElementById('t-max').textContent=E.ticks[1];
  presetsEl.innerHTML='';PRESETS[era].forEach((p,i)=>{const b=document.createElement('button');b.id=`preset-${era}-${i}`;b.innerHTML=`${p.l}<small>${p.s}</small>`;b.onclick=()=>{pretzelEnd=null;p.run?p.run():jumpTo(p.d())};presetsEl.appendChild(b)});
}
timeEl.addEventListener('input',()=>{dragging=true;pretzelEnd=null;jumpTo(+timeEl.value,false)});
timeEl.addEventListener('change',()=>{dragging=false});

/* ===================== loop ===================== */
function frame(){({ptolemy:drawPtolemy,copernicus:drawCopernicus,tycho:drawTycho,kepler:drawKepler})[era]();drawStrip();dateLabel()}
let last=performance.now(),lastSlider=0;
function tick(now){
  const dt=Math.min(.05,(now-last)/1000);last=now;
  if(playing&&!dragging){t+=dt*SPEEDS[si];
    if(pretzelEnd!==null&&t>=pretzelEnd){t=pretzelEnd;pretzelEnd=null;playing=false;si=reduce?0:1;syncCtl()}
    const E=ERAS[era];if(t>E.max){t=E.min;trailFrom=t}}
  frame();
  if(!dragging&&now-lastSlider>200){timeEl.value=t;lastSlider=now}
  timeEl.style.setProperty('--fill',((t-ERAS[era].min)/(ERAS[era].max-ERAS[era].min)*100).toFixed(2)+'%');
  requestAnimationFrame(tick);
}

/* ===================== controls ===================== */
const notes=document.getElementById('notes'),openN=document.getElementById('open-notes');
function setEra(e,fromHash){
  if(!ERAS[e])e='ptolemy';const changed=era!==e;era=e;const d=ERAS[e];pretzelEnd=null;pretzelMode=false;
  if(changed&&!reduce){cv.style.transition='none';cv.style.opacity='.15';requestAnimationFrame(()=>{cv.style.transition='';cv.style.opacity='1'})}
  document.documentElement.dataset.era=e;
  document.getElementById('eyebrow').textContent=d.eyebrow;
  document.getElementById('title').textContent=d.title;
  document.getElementById('gloss').textContent=d.gloss;
  document.querySelectorAll('.eras button').forEach(b=>b.setAttribute('aria-pressed',b.dataset.era===e?'true':'false'));
  notes.querySelectorAll('[data-for]').forEach(n=>n.hidden=n.dataset.for!==e);
  tools.querySelectorAll('[data-only]').forEach(n=>n.hidden=!n.dataset.only.split(' ').includes(e));
  for(const k in OPT){OPT[k]=true;const el=document.getElementById('opt-'+k);if(el)el.checked=true}syncMod();
  cview='sun';scale=(e==='kepler'||e==='tycho')?'inner':'whole';syncView();syncScale();
  focusSel.innerHTML='<option value="">Choose a body…</option>'+bodiesForEra().map(([k,n])=>`<option value="${k}">${n}</option>`).join('');
  setFocus(null);buildChips();
  t=d.start;trailFrom=t-d.trail0;lastDay=null;buildTime();
  if(!fromHash&&location.hash!=='#'+e){try{history.replaceState(null,'','#'+e)}catch(_){location.hash=e}}
  requestAnimationFrame(()=>{layout();frame()});
}
document.querySelectorAll('.eras button').forEach(b=>b.addEventListener('click',()=>setEra(b.dataset.era)));
const playB=document.getElementById('play'),speedB=document.getElementById('speed');
function syncCtl(){playB.textContent=playing?'pause':'resume';playB.setAttribute('aria-label',playing?'Pause':'Resume');speedB.textContent='pace ×'+['½','1','3','8'][si]}
playB.onclick=()=>{playing=!playing;syncCtl()};
speedB.onclick=()=>{si=(si+1)%3;syncCtl()};
const mod=document.getElementById('modified');
const MODTXT={ptolemy:'Modified: this is no longer Ptolemy’s model. Turn all three back on to see his.',copernicus:'Earth held still: the same motions, seen from Earth. Turn it back on for his picture.',tycho:'Modified: this is no longer Tycho’s system. Notice Mercury and Venus now wander far from the Sun, which is never seen in the sky.',kepler:'Modified: this is no longer Kepler’s model. Turn both back on to see his.'};
function syncMod(){mod.hidden=pure();mod.textContent=MODTXT[era]}
for(const k of['epi','ecc','equ','tride','kell','kspd']){document.getElementById('opt-'+k).addEventListener('change',e=>{OPT[k]=e.target.checked;syncMod();if(focus)cardEl.innerHTML=cardHTML(focus)})}
document.getElementById('opt-cmove').addEventListener('change',e=>{pretzelEnd=null;setView(e.target.checked?'sun':'earth')});
document.getElementById('k-areas').addEventListener('change',e=>{KOPT.areas=e.target.checked});
document.getElementById('k-focus').addEventListener('change',e=>{KOPT.focus=e.target.checked});
document.getElementById('k-law3').textContent='Third law (1619): period squared divided by distance cubed comes out nearly the same for every planet. Click a planet to see its value.';
const cSun=document.getElementById('c-sun'),cEarth=document.getElementById('c-earth'),cNote=document.getElementById('c-note');
function syncView(){cSun.setAttribute('aria-pressed',String(cview==='sun'));cEarth.setAttribute('aria-pressed',String(cview==='earth'));
  cNote.textContent=era==='kepler'?(cview==='sun'?'Kepler’s picture: the Sun at one focus of each orbit.':'Held still at Earth, Mars traces loops, like the figure in Astronomia Nova.')
    :(cview==='sun'?'His own picture: the Sun at rest, every planet on a simple circle.':'The same motions with Earth held still. The loops Ptolemy needed epicycles for come back on their own.')}
function setView(v){pretzelMode=false;lastDay=null;cview=v;document.getElementById('opt-cmove').checked=v==='sun';OPT.cmove=v==='sun';if(typeof syncMod==='function')syncMod();syncView();trailFrom=t-ERAS[era].trail0;buildChips()}
cSun.onclick=()=>{pretzelEnd=null;setView('sun')};cEarth.onclick=()=>{pretzelEnd=null;setView('earth')};
const sIn=document.getElementById('s-inner'),sWh=document.getElementById('s-whole'),sNote=document.getElementById('s-note');
function syncScale(){sIn.setAttribute('aria-pressed',String(scale==='inner'));sWh.setAttribute('aria-pressed',String(scale==='whole'));
  sNote.textContent=scale==='inner'?'Close in on Earth, the Sun, Mercury, Venus and Mars, all to scale. Jupiter and Saturn are marked by direction only.':'Everything out to Saturn, to scale. The inner planets crowd close to the center.'}
function setScale(v){scale=v;syncScale();buildChips()}
sIn.onclick=()=>setScale('inner');sWh.onclick=()=>setScale('whole');
focusSel.addEventListener('change',()=>setFocus(focusSel.value));
function hitAt(x,y){let best=null,bd=18;for(const h of hits){const d=Math.hypot(h.x-x,h.y-y);if(d<bd){bd=d;best=h.k}}return best}
cv.addEventListener('click',e=>{const k=hitAt(e.clientX,e.clientY);if(k)setFocus(k===focus?null:k);else if(focus)setFocus(null)});
const nameOf=k=>(bodiesForEra().find(b=>b[0]===k)||[k,k[0].toUpperCase()+k.slice(1)])[1];
cv.addEventListener('mousemove',e=>{const k=hitAt(e.clientX,e.clientY);cv.style.cursor=k?'pointer':'default';
  if(k&&k!==focus){tip.textContent=nameOf(k);tip.style.left=e.clientX+'px';tip.style.top=e.clientY+'px';tip.hidden=false}else tip.hidden=true});
cv.addEventListener('mouseleave',()=>{tip.hidden=true});
document.getElementById('close-card').onclick=()=>setFocus(null);
function showTools(v){if(v&&!wide()&&focus)setFocus(null);tools.hidden=!v;openT.setAttribute('aria-expanded',String(v));layout();frame()}
openT.onclick=()=>showTools(tools.hidden);
document.getElementById('close-tools').onclick=()=>showTools(false);
openN.onclick=()=>{notes.hidden=!notes.hidden;openN.setAttribute('aria-expanded',String(!notes.hidden))};
document.getElementById('close-notes').onclick=()=>{notes.hidden=true;openN.setAttribute('aria-expanded','false')};
addEventListener('keydown',e=>{
  if(e.target!==document.body)return;
  if(e.key===' '){e.preventDefault();playing=!playing;syncCtl()}
  if(e.key==='Escape'){notes.hidden=true;openN.setAttribute('aria-expanded','false');setFocus(null)}
  if(e.key==='ArrowRight'||e.key==='ArrowLeft'){let i=ORDER.indexOf(era);i=(i+(e.key==='ArrowRight'?1:ORDER.length-1))%ORDER.length;setEra(ORDER[i])}
});
addEventListener('hashchange',()=>setEra(location.hash.slice(1),true));
// guided tour
const tourEl=document.getElementById('tour');
function setOpt(k,v){OPT[k]=v;document.getElementById('opt-'+k).checked=v;syncMod()}
const TOUR=[
  {title:'Ptolemy, c. AD 150',dur:10,text:'Earth sits still in the middle. Every planet rides a small circle, the epicycle, carried on a larger off-center circle. The glowing loops are how his system made planets drift backward.',
   go:()=>{setEra('ptolemy');playing=true;si=1}},
  {title:'Checked against his own sky',dur:11,text:'On 15 December AD 130 Ptolemy saw Mars opposite the Sun. Run forward from his own numbers, his model puts Mars right there, in the middle of a backward loop.',
   go:()=>{setEra('ptolemy');jumpTo(PRESETS.ptolemy[0].d(),false);playing=true;si=0;if(wide())setFocus('mars')}},
  {title:'Why he needed epicycles',dur:9,text:'Switch the epicycles off and the loops disappear. Without them Ptolemy could not explain retrograde motion at all.',
   go:()=>{setEra('ptolemy');setFocus(null);setOpt('epi',false);playing=true;si=1},leave:()=>setOpt('epi',true)},
  {title:'Copernicus, 1543',dur:9,text:'The Sun moves to the middle and Earth becomes a planet. Each world now runs on one simple circle, captioned in his own Latin.',
   go:()=>{setEra('copernicus');playing=true;si=1}},
  {title:'Same motions, seen from Earth',dur:11,text:'Hold Earth still and the very same circles trace loops again. Retrograde motion was never a real backward step, just Earth overtaking Mars.',
   go:()=>{setEra('copernicus');setView('earth');playing=true;si=1}},
  {title:'Tycho Brahe, 1588',dur:11,text:'Tycho keeps Earth still but sends the planets around the Sun. Mars\u2019s circle crosses the Sun\u2019s, so the old solid crystal spheres cannot exist.',
   go:()=>{setEra('tycho');playing=true;si=1;if(wide())setFocus('mars')}},
  {title:'Kepler, 1609',dur:11,text:'Working from Tycho\u2019s observations, Kepler gives Mars an ellipse with the Sun at one focus. The shaded wedges all have equal area: Mars sweeps each one in the same time.',
   go:()=>{setEra('kepler');playing=true;si=1}},
  {title:'Mars from Earth, 1580 to 1596',dur:28,text:'The looping path Kepler printed in Astronomia Nova, traced here from his own orbits. One planet, seventeen years.',
   go:()=>{setEra('kepler');PRESETS.kepler[0].run()}},
  {title:'Your turn',dur:0,text:'Click any planet to see the numbers behind it, or open the instruments to take each model apart.',
   go:()=>{playing=true;si=1}}
];
let tIdx=-1,tTimer=null,tStart=0,tPaused=false,tLeft=0;
function tourShow(i){
  if(tIdx>=0&&TOUR[tIdx].leave)TOUR[tIdx].leave();
  tIdx=i;const st=TOUR[i];clearTimeout(tTimer);
  st.go();syncCtl();
  document.getElementById('tour-count').textContent=`${i+1} of ${TOUR.length}`;
  document.getElementById('tour-dots').innerHTML=TOUR.map((_,j)=>`<i class="${j<=i?'on':''}"></i>`).join('');
  document.getElementById('tour-title').textContent=st.title;
  document.getElementById('tour-text').textContent=st.text;
  document.getElementById('tour-next').textContent=i===TOUR.length-1?'finish':'next';
  document.getElementById('tour-back').disabled=i===0;
  tPaused=false;document.getElementById('tour-pause').textContent='pause tour';
  tLeft=st.dur*1000;tStart=performance.now();
  if(st.dur)tTimer=setTimeout(()=>tourNext(),tLeft);
  tourEl.style.animation='none';void tourEl.offsetWidth;tourEl.style.animation='';
}
function tourNext(){if(tIdx<TOUR.length-1)tourShow(tIdx+1);else endTour()}
function startTour(){intro.hidden=true;notes.hidden=true;if(!wide()){tools.hidden=true;openT.setAttribute('aria-expanded','false')}tourEl.hidden=false;tIdx=-1;tourShow(0);layout()}
function endTour(){clearTimeout(tTimer);if(tIdx>=0&&TOUR[tIdx].leave)TOUR[tIdx].leave();tIdx=-1;tourEl.hidden=true;setFocus(null);si=reduce?0:1;playing=true;syncCtl()}
document.getElementById('tour-next').onclick=tourNext;
document.getElementById('tour-back').onclick=()=>{if(tIdx>0)tourShow(tIdx-1)};
document.getElementById('tour-end').onclick=endTour;
document.getElementById('tour-pause').onclick=e=>{const st=TOUR[tIdx];if(!st.dur)return;
  if(!tPaused){clearTimeout(tTimer);tLeft-=performance.now()-tStart;tPaused=true;playing=false;e.target.textContent='resume tour'}
  else{tStart=performance.now();tTimer=setTimeout(()=>tourNext(),Math.max(500,tLeft));tPaused=false;playing=true;e.target.textContent='pause tour'}syncCtl()};
document.getElementById('start-tour').onclick=startTour;
function tourBar(now){if(!tourEl.hidden&&tIdx>=0){const st=TOUR[tIdx];const f=st.dur?(tPaused?1-tLeft/(st.dur*1000):((st.dur*1000-tLeft)+(now-tStart))/(st.dur*1000)):1;document.getElementById('tour-bar').style.width=Math.min(100,f*100)+'%'}requestAnimationFrame(tourBar)}
requestAnimationFrame(tourBar);
// intro
const intro=document.getElementById('intro');
function closeIntro(e){intro.hidden=true;if(e&&e!==era)setEra(e);try{sessionStorage.setItem('th-intro','1')}catch(_){}}
document.getElementById('begin').onclick=()=>closeIntro();
document.getElementById('take-tour').onclick=()=>{closeIntro();startTour()};
intro.querySelectorAll('[data-go]').forEach(b=>b.onclick=()=>closeIntro(b.dataset.go));
document.getElementById('about').onclick=()=>{intro.hidden=false;document.getElementById('begin').focus()};
addEventListener('keydown',e=>{if(!intro.hidden&&(e.key==='Escape'||e.key==='Enter')){e.preventDefault();closeIntro()}},true);
try{if(sessionStorage.getItem('th-intro'))intro.hidden=true}catch(_){}
if(!intro.hidden)requestAnimationFrame(()=>document.getElementById('begin').focus());
addEventListener('resize',()=>{layout();frame()});
tools.hidden=true;openT.setAttribute('aria-expanded','false'); // instruments start closed; open from the bottom bar
syncCtl();setEra(location.hash.slice(1)||'ptolemy',true);layout();frame();
(document.fonts&&document.fonts.ready?document.fonts.ready:Promise.resolve()).then(()=>{layout();frame()});
requestAnimationFrame(tick);
})();
