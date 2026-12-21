const clips=DATA.clips, first=clips[0];
let c=first,i=3,playing=false,start=0,position=0,rotation=0,leg='L',panel='foot',muscle='VL',metric='fy';
const names={walk:'歩行',run:'走行'}, angles={hip:'股関節 屈曲',knee:'膝関節 屈曲',ankle:'足関節 背屈',mtp:'母趾 MP 伸展'};
const bones={'hips':'骨盤','sacrum':'仙骨','ilium':'腸骨','chest':'胸郭','clavicle':'鎖骨','scapula':'肩甲骨','upper_arm':'上腕','forearm':'前腕','hand':'手','thigh':'大腿','shin':'下腿','foot':'足関節','calc':'後足部','mid':'中足部','fore':'前足部','head':'頭部','patella':'膝蓋骨'};
const relative=Object.keys(first.frames[0].a).filter(k=>k.endsWith('_x')&&k.includes('_to_')&&!k.includes('.R')).map(k=>k.slice(0,-2));
let pair='chest_to_scapula.L';
function bone(n){const id=n.replace(/\.[LR]$/,'');return bones[id]||id.replace(/^v/,'').replace(/^met(\d)$/,'第$1中足骨');}
function pairName(k){return k.split('_to_').map(bone).join(' → ');}
const localPair=()=>pair.replaceAll('.L','.'+leg);
const selectedMuscle=()=>leg+'_'+muscle;
const stat=(n,v,u='',places=1)=>'<div class="stat">'+xml(n)+'<div><strong>'+fmt(v,places)+'</strong><small>'+xml(u)+'</small></div></div>';
const box=(stats,p)=>'<div class="stats">'+stats+'</div><p>'+xml(p)+'</p>';
const pressed=(group,value)=>document.querySelectorAll('[data-'+group+']').forEach(b=>b.setAttribute('aria-pressed',b.dataset[group]===value));
const addOption=(el,v,t)=>el.add(new Option(t,v));
function options(){
  const host=$('options');host.replaceChildren();
  $('title').textContent={foot:'母趾と接地',balance:'左右の位置と床反力',joint:'関節の回転',muscle:'筋の模式経路'}[panel];
  if(!['joint','muscle'].includes(panel))return;
  const el=document.createElement('select');host.append(el);el.id='target';
  if(panel==='muscle'){
    el.setAttribute('aria-label','筋の種類');
    CODES.forEach((v,j)=>addOption(el,v,MUSCLES[j]+'　'+v));el.value=muscle;
    el.onchange=()=>{muscle=el.value;setMetric('cue');};
  }else{
    el.setAttribute('aria-label','相対角を調べる分節の組');
    relative.forEach(v=>addOption(el,v,pairName(v)));el.value=pair;
    el.onchange=()=>{pair=el.value;setMetric('relative');};
  }
}
function balanceFigure(f){
  const d=f.d;
  const rows=[['骨盤中心',f.p.hips[0],INK],['全身重心',1000*d.body_x,BLUE],['力学用重心',1000*d.ref_x,'#af6b00'],['合成 CoP',d.cop_x===null?null:1000*d.cop_x,INK]];
  const range=10*Math.ceil(Math.max(40,...c.frames.map(x=>Math.max(Math.abs(x.p.hips[0]),1000*Math.abs(x.d.cop_x||0),1000*Math.abs(x.d.ref_x),1000*Math.abs(x.d.body_x))))/10);
  let a='<svg viewBox="0 0 350 154" role="img" aria-label="本人の左右の座標">';
  a+=type(82,17,'右 −'+range)+type(179,17,'0',MUTE,12,'middle')+type(276,17,'+'+range+' 左',MUTE,12,'end')+type(342,17,'mm',MUTE,12,'end')+line([[179,24],[179,137]],'#b5c8ce',1.2);
  rows.forEach(([label,x,col],j)=>{
    const y=39+j*30;
    a+=type(2,y+4,label,INK,12)+line([[82,y],[276,y]],GRID,1.5)+type(342,y+4,fmt(x,1),col,13,'end',620);
    if(x!==null){
      const at=[179+97*x/range,y];
      a+=line([[179,y],at],col,2.2)+(j===3?diamond(at,6):dot(at,4.6,j===1?'white':j===2?GOLD:col,1.8,col));
    }
  });
  return a+'</svg>';
}
function muscleFigure(f,tag){
  let a='<svg class="musclePlot" viewBox="0 0 350 96" role="img" aria-label="左右の筋の演出強度">';
  for(const [j,s] of SIDES.entries()){
    const y=j*32+22,v=f.m[s+'_'+tag+'_cue'];
    a+=type(12,y+4,LABEL[s],COLOUR[s],14,'start',650)+line([[47,y],[275,y]],GRID,12)
      +line([[47,y],[47+228*v,y]],COLOUR[s],12)+type(338,y+4,fmt(v,2),INK,15,'end',610);
  }
  return a+type(47,81,'0',MUTE,11,'middle')+type(161,81,'演出強度',MUTE,11,'middle')+type(275,81,'1',MUTE,11,'middle')+'</svg>';
}
function renderInfo(f){
  const k=leg+'_',side=LABEL[leg],d=f.d;
  let a='';
  if(panel==='foot'){
    a=footFigure(f,leg)+box(stat(side+'母趾 MP 伸展',f.a[k+'mtp'],'°')+stat(side+'足関節 背屈',f.a[k+'ankle'],'°')
        +stat('踵の高さ',f.p['heel.'+leg][1],'mm')+stat(side+'足の鉛直床反力',d[k+'Fy'],'N'),
        '黄色は母趾MP。第1中足骨に対する角度で、静止立位を0°に補正していません。下の3点は足底の接触判定点です。');
  }else if(panel==='balance'){
    a=balanceFigure(f)+box(stat(side+'足　鉛直分力',d[k+'Fy'],'N')+stat(side+'足　前後分力',d[k+'Fz'],'N')
      +stat('重力　下向き',-d.gravity_N,'N')+stat(side+'床反力の膝まわり',groundMoment(f,leg),'N·m'),
      '本人の左・上・前を正とします。膝まわりの値はこの足の床反力によるX軸成分のみで、関節の正味のモーメントは含みません。');
  }else if(panel==='joint'){
    a='<div class="joints">';
    for(const [key,t] of Object.entries(angles))a+='<button data-curve="'+key+'" aria-pressed="'+(metric===key)+'">'+side+t+'<b>'+fmt(f.a[k+key])+'°</b></button>';
    a+='</div><div class="row"><b>選択した相対角</b><button data-curve="relative">3軸を表示</button></div>';
    a+='<div class="stats" style="grid-template-columns:repeat(3,1fr)">'+['x','y','z'].map(ax=>stat(ax.toUpperCase(),f.a[localPair()+'_'+ax],'°',2)).join('')+'</div><p>紫の輪が選択した部位です。相対角は親に対する子の回転を Z・Y・X 順に分解した値です。屈曲などの表示は正方向を別途そろえています。</p>';
  }else{
    const s=selectedMuscle();
    a=muscleFigure(f,muscle)+box(stat(side+'経路長',f.m[s+'_cm'],'cm',2)+stat('平均長で割った伸縮速度',f.m[s+'_rate'],'1/s',3)
      +stat('演出強度',f.m[s+'_cue'],'',2)+stat('1周期の平均長',c.frames.reduce((r,x)=>r+x.m[s+'_cm'],0)/c.frames.length,'cm',2),
      '紫の線は筋を簡略化した経路です。伸縮速度は伸びる向きが正です。演出強度は0〜1で与え、筋電図や張力の推定には使えません。');
  }
  const focused=$('details').contains(document.activeElement)?document.activeElement.dataset.curve:null;
  $('details').innerHTML=a;
  if(focused)$('details').querySelector('[data-curve="'+focused+'"]').focus({preventScroll:true});
}
const forces=(key,title,tip)=>({title,tip,n:1,series:[['合計',INK,f=>f.d[key]],...SIDES.map(s=>[LABEL[s],COLOUR[s],f=>f.d[s+'_'+key]])]});
const axisColours=[PURPLE,BLUE,'#ad5b23'];
const both=(key,u,tip,get,n=1)=>({title:key+'（'+u+'）',tip,n,series:SIDES.map(s=>[LABEL[s],COLOUR[s],f=>get(f,s)])});
const quantities={
  fy:forces('Fy','床反力　鉛直（N）','上向きが正。合計は左右の和です。'),
  fz:forces('Fz','床反力　前後（N）','進行方向が正。左右の制動と推進を足し合わせます。'),
  fx:forces('Fx','床反力　左右（N）','本人の左向きが正です。'),
  bw:{title:'鉛直力と重力（体重比）',tip:'体重で割った値です。重力の大きさを1とします。',n:2,series:[['鉛直力',INK,f=>f.d.vertical_BW],['重力の大きさ',PURPLE,()=>1]]},
  x:{title:'骨盤・重心・CoP　左右（mm）',tip:'本人の左が正。無荷重時のCoPは空白です。',n:1,series:[['骨盤',PURPLE,f=>f.p.hips[0]],['全身重心',BLUE,f=>f.d.body_x*1000],['力学用','#a56204',f=>f.d.ref_x*1000],['CoP',INK,f=>f.d.cop_x===null?null:f.d.cop_x*1000]]},
  y:{title:'重心の高さ（mm）',tip:'床面からの高さ。縦軸を拡大しています。',n:1,zoom:true,series:[['全身重心',BLUE,f=>f.d.body_y*1000],['力学用','#a56204',f=>f.d.ref_y*1000]]},
  residual:{title:'重心の差（mm）',tip:'分節から求めた全身重心と力学用重心との差。実測に対する誤差ではありません。',n:2,series:[['3次元距離',PURPLE,f=>1000*Math.hypot(...['x','y','z'].map(ax=>f.d['body_'+ax]-f.d['ref_'+ax]))]]},
  ...Object.fromEntries(Object.entries(angles).map(([k,t])=>[k,both(t,'°','相対回転から取り出した目安です。静止姿勢の角度は引いていません。',(f,s)=>f.a[s+'_'+k])])),
  pelvis:{title:'骨盤の回転（°）',tip:'空間に対する骨盤全体の回転。Xが前後傾、Yが回旋、Zが左右の傾きです。',n:2,series:['x','y','z'].map((ax,j)=>[ax.toUpperCase(),axisColours[j],f=>f.a['hips_'+ax]])},
  moment:both('各足の床反力による膝まわり','N·m','各足の床反力の寄与だけを表示。X軸まわりで、無荷重時は0です。',(f,s)=>groundMoment(f,s)),
  relative:{title:'選択した分節の相対角（°）',tip:'「関節」で親と子を選べます。',n:2,series:['x','y','z'].map((ax,j)=>[ax.toUpperCase(),axisColours[j],f=>f.a[localPair()+'_'+ax]])},
  cue:both('筋の演出強度','0〜1','「筋」で選んだ模式経路。活動の演出値です。',(f,s)=>f.m[s+'_'+muscle+'_cue'],2),
  length:both('筋の経路長','cm','「筋」で選んだ経路の折れ線の長さです。',(f,s)=>f.m[s+'_'+muscle+'_cm'],2),
  rate:both('筋の伸縮速度','1/s','長さの変化を1周期の平均長で割った値です。正が伸びる向きです。',(f,s)=>f.m[s+'_'+muscle+'_rate'],3)
};
quantities.length.zoom=true;
let plotX,plotY,plotWidth;
function plot(){
  const g=quantities[metric],N=c.frames.length;
  plotWidth=Math.max(320,$('graph').clientWidth);
  $('plot').setAttribute('viewBox','0 0 '+plotWidth+' 142');
  const curves=g.series.map(([,col,get])=>[col,c.frames.map(get)]);
  const values=curves.flatMap(([,v])=>v.filter(x=>x!==null));
  let hi=Math.max(...values),lo=Math.min(...values);
  if(!g.zoom){lo=Math.min(0,lo);hi=Math.max(0,hi);}
  if(metric==='cue')hi=1;
  const range=hi-lo||1,precision=Math.max(0,1-Math.floor(Math.log10(range)));
  const x=plotX=j=>47+(plotWidth-65)*j/N,y=plotY=v=>86-72*(v-lo)/range;
  let a='';
  for(const v of [hi,(hi+lo)/2,lo])a+=line([[x(0),y(v)],[x(N),y(v)]],GRID,1)+type(40,y(v)+4,fmt(v,precision),MUTE,11,'end');
  if(hi>0&&lo<0)a+=line([[x(0),y(0)],[x(N),y(0)]],'#aebfc3',1.3);
  for(let j=0;j<=10;j++){
    const X=x(N*j/10);
    a+=line([[X,9],[X,116]],GRID,1,'stroke-dasharray="3 4"');
    if(plotWidth>550||j%2===0)a+=type(X,134,j*10+'%',MUTE,11,'middle');
  }
  for(const [j,s] of SIDES.entries()){
    const y0=100+11*j;
    a+=type(35,y0+4,LABEL[s],COLOUR[s],10,'end',600)+line([[x(0),y0],[x(N),y0]],'#eef3f4',6);
    for(let b=0;b<N;b++)if(c.frames[b].d[s+'_contact'])a+='<rect x="'+x(b)+'" y="'+(y0-3)+'" width="'+(x(1)-x(0)+.14)+'" height="6" fill="'+COLOUR[s]+'"/>';
  }
  for(const [idx,[col,v]] of curves.entries()){
    let path='',inside=false;
    for(let b=0;b<=N;b++){
      const val=v[b%N];
      if(val!==null)path+=(inside?'L':'M')+pt([x(b),y(val)]);
      inside=val!==null;
    }
    a+='<path d="'+path+'" fill="none" stroke="'+col+'" stroke-width="2.25" stroke-linecap="round" stroke-linejoin="round" '+(metric==='x'&&idx===2||metric==='y'&&idx===1?'stroke-dasharray="5 5"':'')+'/>';
  }
  $('plot').innerHTML=a+'<g id="cursor"></g>';
  $('plotNote').textContent=(metric==='relative'?pairName(localPair())+'　':['cue','length','rate'].includes(metric)?MUSCLES[CODES.indexOf(muscle)]+'　':'')+g.tip;
}
function updateCursor(f){
  const g=quantities[metric],px=plotX(i);
  let a=line([[px,5],[px,118]],INK,1.25);
  $('legend').innerHTML=g.series.map(([label,col,get])=>{
    const val=get(f);
    if(val!==null)a+=dot([px,plotY(val)],3.8,'white',2.3,col);
    return '<span style="color:'+col+'"><i></i>'+label+'<b>'+fmt(val,g.n)+'</b></span>';
  }).join('');
  $('cursor').innerHTML=a;
}
function draw(){
  const f=c.frames[i],total=c.frames.length;
  const cfg=Object.fromEntries(['forces','weight','centres','detail'].map(k=>[k,$(k).checked]));
  if(panel==='muscle')cfg.muscle=selectedMuscle();
  if(panel==='joint')cfg.joint=localPair().split('_to_')[1];
  $('side').innerHTML=pose(c,f,90,cfg);
  $('front').innerHTML=pose(c,f,[0,-45,180][rotation],cfg);
  $('rotate').textContent=['正面 ↻','斜め ↻','背面 ↻'][rotation];
  $('orientation').textContent=['画面右が本人の左','左前方から','画面左が本人の左'][rotation];
  $('phase').textContent=fmt(i*100/total)+' %';
  $('frame').textContent=fmt(i/c.fps,3)+' 秒';
  $('event').textContent=support(f)+'　⇥';
  $('scrub').value=i;
  $('scrub').setAttribute('aria-valuetext',fmt(i*100/total)+'%、'+support(f));
  renderInfo(f);updateCursor(f);
}
function showClip(clip){
  i=Math.round(i*clip.frames.length/c.frames.length)%clip.frames.length;c=clip;
  const n=c.frames.length;
  $('scrub').max=n-1;
  pressed('mode',c.mode);
  $('metrics').innerHTML=[['身長',fmt(c.height_cm),'cm'],['体重',c.mass_kg,'kg'],['速度',fmt(c.speed_m_s,2),'m/s'],['歩幅',fmt(c.step_cm),'cm'],['歩隔',fmt(c.width_cm),'cm'],['歩調',fmt(120*c.fps/n,0),'歩/分'],['1周期',fmt(n/c.fps,2),'秒']].map(([t,v,u])=>'<div><small>'+t+'</small><strong>'+v+'</strong>'+u+'</div>').join('');
  for(const type of ['csv','bvh']){
    const name=c.id+'.'+type;
    $(type).dataset.file=name;$(type).title=name;
  }
  resetTime();plot();draw();
}
function choose(mode){
  const clip=clips.find(x=>x.id===$('profile').value+'_'+mode);
  if(clip)showClip(clip);
}
function setMetric(id){
  metric=id;$('quantity').value=id;plot();draw();
}
function setPanel(v,curve){
  panel=v;pressed('panel',v);options();
  setMetric(curve||{balance:'x',foot:'mtp',joint:'relative',muscle:'cue'}[v]);
}
function resetTime(){start=performance.now();position=i;}
function stop(){
  playing=false;
  $('play').textContent='▶';$('play').setAttribute('aria-label','再生');
}
let raf=0;
function tick(now){
  if(!playing)return;
  const n=c.frames.length;
  const next=Math.floor(position+Math.max(0,now-start)*.001*c.fps*Number($('speed').value))%n;
  if(i!==next){i=next;draw();}
  raf=requestAnimationFrame(tick);
}
function toggle(){
  if(playing){stop();return;}
  playing=true;resetTime();$('play').textContent='Ⅱ';$('play').setAttribute('aria-label','停止');
  cancelAnimationFrame(raf);raf=requestAnimationFrame(tick);
}
function seek(j){stop();i=(j+c.frames.length)%c.frames.length;draw();}
function changes(){
  const list=c.frames;
  return list.map((f,j)=>j).filter(j=>support(list[j])!==support(list[(j+list.length-1)%list.length]));
}
function story(){
  stop();
  const n=c.frames.length,events=changes();
  const indices=events.flatMap((j,k)=>[j,Math.floor((j+(events[k+1]??n))/2)]);
  const w=1840,h=554;
  let a='<svg xmlns="http://www.w3.org/2000/svg" font-family="Hiragino Sans, Yu Gothic, sans-serif" viewBox="0 0 '+w+' '+h+'" width="'+w+'" height="'+h+'" role="img" aria-label="1周期の動作の連続図"><rect width="100%" height="100%" fill="white"/>';
  a+=type(32,50,c.name+'　'+names[c.mode],INK,30,'start',700)+type(680,49,fmt(c.speed_m_s,2)+' m/s　　1周期 '+fmt(n/c.fps,3)+' 秒',MUTE,22)
    +type(1764,48,'合成動作　／　時間間隔は不均等',MUTE,19,'end');
  a+=line([[30,72],[1810,72]],GRID,2);
  indices.forEach((j,k)=>{
    const x=150+k*220,f=c.frames[j];
    if(k)a+=line([[x-110,94],[x-110,476]],GRID,1);
    a+=type(x,113,fmt(100*j/n)+'%',INK,23,'middle',620);
    a+='<g transform="translate('+(x-164)+' 119) scale(.82)">'+pose(c,f,90,{forces:true,weight:true,centres:true,detail:true,bare:true})+'</g>';
    a+=type(x,463,support(f),INK,20,'middle');
  });
  a+=line([[30,490],[1810,490]],GRID,2)+type(34,529,'本人の左',COLOUR.L,19)+type(167,529,'本人の右',COLOUR.R,19)
    +type(322,529,'上向きの矢印は床反力',INK,19)+type(570,529,'下向きは重力',PURPLE,19)+type(782,529,'黄は力学用重心、青は全身重心、黒のひし形は合成CoP',MUTE,19)+type(1792,529,'GAIT MOTION LAB',INK,16,'end',650);
  $('story').innerHTML=a+'</svg>';
  $('sheet').showModal();
}
function downloadFile(blob, name){
  const link=document.createElement('a');
  link.href=URL.createObjectURL(blob);link.download=name;
  document.body.append(link);link.click();link.remove();
  setTimeout(()=>URL.revokeObjectURL(link.href),10000);
}
const exportsByName=JSON.parse($('exports').textContent);
for(const type of ['csv','bvh'])$(type).onclick=()=>{
  const file=$(type).dataset.file;
  const bytes=Uint8Array.from(atob(exportsByName[file]),char=>char.charCodeAt(0));
  downloadFile(new Blob([bytes],{type:'application/octet-stream'}),file);
};
function downloadSvg(){
  const svg=new XMLSerializer().serializeToString($('story').firstElementChild);
  downloadFile(new Blob([svg],{type:'image/svg+xml;charset=utf-8'}),c.id+'_sequence.svg');
}
for(const x of clips)if(x.mode==='walk')addOption($('profile'),x.id.slice(0,-5),x.name+'　'+x.age+'歳');
for(const [k,q] of Object.entries(quantities))addOption($('quantity'),k,q.title);
$('quantity').onchange=()=>{
  const v=$('quantity').value;
  if(['cue','length','rate'].includes(v))setPanel('muscle',v);
  else if(['hip','knee','ankle','relative','pelvis'].includes(v))setPanel('joint',v);
  else if(v==='mtp')setPanel('foot',v);
  else setPanel('balance',v);
};
$('profile').onchange=()=>choose(c.mode);
$('play').onclick=toggle;
$('prev').onclick=()=>seek(i-1);$('next').onclick=()=>seek(i+1);
$('event').onclick=()=>seek(changes().find(j=>j>i)??0);
$('speed').onchange=resetTime;
$('rotate').onclick=()=>{rotation=(rotation+1)%3;draw();};
$('scrub').oninput=e=>seek(Number(e.target.value));
$('about').onclick=()=>{stop();$('guide').showModal();};
$('sequence').onclick=story;$('save').onclick=downloadSvg;
for(const k of ['forces','weight','detail','centres'])$(k).onchange=draw;
document.querySelectorAll('[data-mode]').forEach(b=>b.onclick=()=>choose(b.dataset.mode));
document.querySelectorAll('[data-panel]').forEach(b=>b.onclick=()=>setPanel(b.dataset.panel));
document.querySelectorAll('[data-close]').forEach(b=>b.onclick=()=>b.closest('dialog').close());
document.querySelectorAll('[data-leg]').forEach(b=>b.onclick=()=>{leg=b.dataset.leg;pressed('leg',leg);plot();draw();});
$('details').onpointerdown=stop;
$('details').onclick=e=>{const b=e.target.closest('[data-curve]');if(b){stop();setMetric(b.dataset.curve);}};
function drag(e){
  const box=$('graph').getBoundingClientRect();
  const frac=(e.clientX-box.left-47)/(box.width-65);
  const n=c.frames.length;seek(Math.min(n-1,Math.max(0,Math.round(frac*n))));
}
$('graph').onpointerdown=e=>{if(e.button===0){$('graph').setPointerCapture(e.pointerId);drag(e);}};
$('graph').onpointermove=e=>{if($('graph').hasPointerCapture(e.pointerId))drag(e);};
window.addEventListener('keydown',e=>{
  if(e.metaKey||e.ctrlKey||e.altKey||document.querySelector('dialog[open]')||e.target.matches('select'))return;
  if(e.code==='Space'&&!e.target.matches('input[type=checkbox],a')&&(!e.target.matches('button')||e.target.matches('#play,#prev,#next,#event'))){toggle();e.preventDefault();}
  if(e.key==='ArrowLeft'||e.key==='ArrowRight'){seek(i+(e.key==='ArrowLeft'?-1:1));e.preventDefault();}
});
document.addEventListener('visibilitychange',()=>{if(document.hidden)stop();});
window.addEventListener('resize',()=>{plot();updateCursor(c.frames[i]);});
pressed('panel',panel);pressed('leg',leg);options();showClip(first);


// A single-frame calculation. This does not feed a perturbed CoP back into the solver.
let checkSide='L';
function compute(){
  const f=c.frames[i],s=checkSide,d=f.d,k=s+'_',fy=d[k+'Fy'],fz=d[k+'Fz'];
  const [,ymm,zmm]=f.p['shin.'+s];
  const ky=ymm*.001,kz=zmm*.001,cz=d[k+'cop_z'];
  $('case').textContent=c.name+'　'+names[c.mode]+'　'+fmt(d.t_s,3)+' 秒';
  pressed('check',s);
  $('jointTitle').textContent=LABEL[s]+'膝まわりの床反力の寄与';
  $('addition').innerHTML=['z','y'].map((ax,j)=>{
    const a=d['L_F'+ax],b=d['R_F'+ax];
    return '<div class="sum"><span>'+(j?'鉛直':'前後')+'</span><span class="l">左 '+fmt(a,2)+'</span><span class="r">右 '+fmt(b,2)+'</span><b>計 '+fmt(a+b,2)+' N</b></div>';
  }).join('')+'<p>進行方向と上向きが正。左右の力は丸める前に足しています。</p>';
  $('trial').hidden=fy<=0;$('shift').value=0;
  if(fy<=0){
    $('working').innerHTML='<p class="equation">この足の荷重は0 Nです。CoPは定義できず、床反力の寄与は0 N·mです。</p>';
    return;
  }
  const normal=(kz-cz)*fy,shear=-ky*fz;
  $('working').innerHTML='<div class="equation"><b>（膝の前後位置 − CoPの前後位置）× 鉛直分力 − 膝の高さ × 前後分力</b><br>（'+fmt(kz,5)+' − '+fmt(cz,5)+'）× '+fmt(fy,2)+' − '+fmt(ky,5)+' ×（'+fmt(fz,2)+'）<br>鉛直分 '+fmt(normal,2)+' ＋ 前後分 '+fmt(shear,2)+' ＝ <strong>'+fmt(normal+shear,2)+' N·m</strong></div><p>位置は m、力は N です。各項を丸める前に合計します。</p>';
  shiftPoint();
}
function shiftPoint(){
  const f=c.frames[i],v=Number($('shift').value),fy=f.d[checkSide+'_Fy'];
  const delta=-v*.001*fy;
  $('offset').textContent=(v>0?'+':'')+v+' mm';
  $('result').textContent=fmt(groundMoment(f,checkSide)+delta,2)+' N·m　（変化 '+(delta>0?'+':'')+fmt(delta,2)+' N·m）';
}
$('compute').onclick=()=>{stop();checkSide=leg;compute();$('calc').showModal();};
$('shift').oninput=shiftPoint;
$('zero').onclick=()=>{$('shift').value=0;shiftPoint();};
document.querySelectorAll('[data-check]').forEach(b=>b.onclick=()=>{checkSide=b.dataset.check;compute();});
$('loaded').onclick=()=>{
  const n=c.frames.length,key=checkSide+'_Fy';
  let j=i;
  for(let t=1;t<=n;t++){
    j=(i+t)%n;
    if(c.frames[j].d[key]>0&&c.frames[(j+n-1)%n].d[key]===0)break;
  }
  seek(j);compute();
};
