// All drawing units below are local SVG pixels. Pose points are millimetres.
const $ = id => document.getElementById(id);
const INK='#163747', MUTE='#536e7d', GRID='#dfE9ec', GOLD='#ffbe31', BLUE='#286da4', PURPLE='#8351a3';
const SIDES=['L','R'], COLOUR={L:'#007c72',R:'#bf4f2a'}, LABEL={L:'左',R:'右'};
const CODES=['SCM','SSC','UT','LT','LS','SA','RH','PD','TRI','BB','ES','MF','EO','TrA','GMAX','GM','IP','VL','BF','TA','SOL','GAS'];
const MUSCLES=['胸鎖乳突筋','頭半棘筋','僧帽筋上部','僧帽筋下部','肩甲挙筋','前鋸筋','大菱形筋','三角筋後部','上腕三頭筋','上腕二頭筋','脊柱起立筋','多裂筋','外腹斜筋','腹横筋','大殿筋','中殿筋','腸腰筋','外側広筋','大腿二頭筋','前脛骨筋','ヒラメ筋','腓腹筋'];
const SPINE = ['sacrum',...['L','T','C'].flatMap((s,j)=>Array.from({length:[5,12,7][j]},(_,i)=>'v'+s+([5,12,7][j]-i))),'head'];
const fmt=(v,n=1)=>v===null||!Number.isFinite(v)?'—':(Math.abs(v)<.5*10**(-n)?0:v).toFixed(n);
const xml=s=>String(s).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;');
const pt=([x,y])=>fmt(x)+','+fmt(y);
function line(points,c=INK,w=2,opts=''){
  return '<polyline points="'+points.map(pt).join(' ')+'" stroke="'+c+'" stroke-width="'+w+'" stroke-linejoin="round" stroke-linecap="round" fill="none" '+opts+'/>';
}
function dot([x,y],r,c,w=0,stroke=c){
  return '<circle cx="'+fmt(x)+'" cy="'+fmt(y)+'" r="'+r+'" fill="'+c+'" stroke="'+stroke+'" stroke-width="'+w+'"/>';
}
function type(x,y,t,c=MUTE,size=12,align='start',bold=500){
  return '<text x="'+fmt(x)+'" y="'+fmt(y)+'" fill="'+c+'" font-size="'+size+'" text-anchor="'+align+'" font-weight="'+bold+'">'+xml(t)+'</text>';
}
function diamond([x,y],r,c=INK){
  return '<polygon points="'+[[x-r,y],[x,y+r],[x+r,y],[x,y-r]].map(pt).join(' ')+'" fill="'+c+'" stroke="white" stroke-width="1"/>';
}
function arrow(a,b,c,w){
  const x=b[0]-a[0],y=b[1]-a[1],l=Math.hypot(x,y);
  if(l<.55)return '';
  const dx=x/l,dy=y/l,h=Math.min(10,l*.7);
  const q=[b[0]-dx*h,b[1]-dy*h];
  const v=[[q[0]+dy*h*.48,q[1]-dx*h*.48],b,[q[0]-dy*h*.48,q[1]+dx*h*.48]];
  return line([a,q],c,w)+'<polygon points="'+v.map(pt).join(' ')+'" fill="'+c+'"/>';
}
function support(f){
  const d=f.d;
  return d.L_contact?(d.R_contact?'両脚支持':'左脚支持'):(d.R_contact?'右脚支持':'浮遊');
}
function groundMoment(f,s,joint='shin'){
  // Only r x F from this foot, about the chosen joint. SI inputs.
  const k=s+'_',d=f.d,p=f.p[joint+'.'+s];
  return d[k+'Fy']===0 ? 0 : -p[1]*.001*d[k+'Fz']-(d[k+'cop_z']-p[2]*.001)*d[k+'Fy'];
}
function footNames(n,k){
  return ['met'+n,'MTP'+n,...(n===1?['IP1']:['PIP'+n,'DIP'+n]),'tip'+n].map(a=>a+k);
}
function pose(c,f,yaw,opts){
  const {p,d}=f,H=c.height_cm*10,scale=328/H,ground=366;
  const t=yaw*Math.PI/180, dx=Math.cos(t), dz=Math.sin(t);
  const project=([x,y,z])=>[200+(x*dx+z*dz)*scale,ground-y*scale];
  const q=n=>project(p[n]);
  const chain=(names,col,w,attrs='')=>line(names.map(q),col,w,attrs);
  const node=(n,col,r=4)=>dot(q(n),r,'white',1.95,col);
  let a='';
  if(!opts.bare){
    for(let y=ground-500*scale;y>28;y-=500*scale)
      a+=line([[29,y],[371,y]],GRID,.8,'stroke-dasharray="3 6"');
    a+=line([[200,26],[200,ground]],'#cedde0',1,'stroke-dasharray="4 5"');
    const bar=scale*500;
    a+=line([[36,ground],[36,ground-bar]],'#a5bac2',1)+type(26,ground-bar/2,'50',MUTE,10,'middle')
      +type(26,ground-bar/2+12,'cm',MUTE,9,'middle');
    for(const y of [ground,ground-bar])a+=line([[32,y],[40,y]],'#a5bac2',1);
  }
  a+=line([[opts.bare?69:23,ground],[opts.bare?331:377,ground]],'#98acb4',1.4);
  const legs=(s)=>{
    const k='.'+s, col=COLOUR[s];
    const leg=['thigh','shin','foot'].map(x=>x+k),arm=['upper_arm','forearm','hand'].map(x=>x+k);
    let b=chain(leg,col,5.4)+chain(arm,col,4.5)+chain(['hand'+k,'hand'+k+'_end'],col,3.7);
    b+=chain(['heel'+k,'toe'+k,'toe'+k+'_end'],col,2.6);
    b+=chain(['heel'+k,'foot'+k,'toe'+k],col,2);
    if(opts.detail){
      b+=chain(['foot'+k,'calc'+k,'mid'+k,'fore'+k],col,1.55);
      for(const j of [1,3,5])b+=chain(['fore'+k,...footNames(j,k)],col,1.2);
      b+=dot(q('patella'+k),2.3,col);
      for(const n of ['heel'+k,'toe'+k,'toe'+k+'_end'])if(Math.abs(p[n][1])<.01)b+=dot(q(n),3.2,col,.8,'white');
    }
    return b+leg.map(n=>node(n,col,4.5)).join('')+arm.map(n=>node(n,col,3.8)).join('');
  };
  const far = yaw===180?'R':'L',near=far==='R'?'L':'R';
  a+='<g opacity="'+(Math.abs(dz)>.85?.70:1)+'">'+legs(far)+'</g>';
  a+=chain(opts.detail?SPINE:['hips','lower_chest','chest','neck','head'],INK,3.4);
  if(opts.detail){
    for(const n of SPINE.slice(1,-1))a+=dot(q(n),n.includes('C')?1.55:2.05,'white',1.25,INK);
  }
  for(const s of SIDES){
    const k='.'+s, col=COLOUR[s];
    a+=chain(['sacrum','thigh'+k,'hips'],INK,2.1);
    a+=chain(['vT1','scapula'+k,'upper_arm'+k],INK,2.2);
    if(opts.detail){
      a+=chain(['sacrum','ilium'+k,'asis'+k,'pub'+k,'thigh'+k,'ilium'+k],col,1.65);
      a+=chain(['vT2','clavicle'+k,'scapula'+k],col,2);
      for(const n of ['ilium','asis','scapula','clavicle'])a+=node(n+k,col,2.4);
    }
  }
  a+=chain(['thigh.L','thigh.R'],INK,2.6)+node('hips',INK,3);
  const bot=q('head'), top=q('head_end'), ht=Math.hypot(top[0]-bot[0],top[1]-bot[1]);
  const hx=(top[0]+bot[0])/2,hy=(top[1]+bot[1])/2;
  a+='<g transform="translate('+fmt(hx)+' '+fmt(hy)+') rotate('+fmt(Math.atan2(top[0]-bot[0],bot[1]-top[1])*180/Math.PI)+')">'
    +'<ellipse rx="'+fmt(ht*.388)+'" ry="'+fmt(ht*.5)+'" fill="#edf3f4" stroke="'+INK+'" stroke-width="2.8"/>';
  if(Math.abs(dz)>.15)a+=line([[ht*.35*dz,-3],[ht*.50*dz,ht*.07],[ht*.34*dz,ht*.12]],INK,2);
  a+='</g>'+legs(near);
  if(opts.muscle){
    const pts=f.paths[opts.muscle].map(project);
    a+=line(pts,'#fff',9)+line(pts,'#9b3387',3+5*f.m[opts.muscle+'_cue']);
    for(const pt of pts)a+=dot(pt,2.6,'white',1.5,'#9b3387');
  }
  if(opts.joint){
    const v=q(opts.joint);
    a+=dot(v,9,'none',2.2,'#9b3387');
  }
  const com=project([d.body_x*1000,d.body_y*1000,d.body_z*1000]);
  const ref=project([d.ref_x*1000,d.ref_y*1000,d.ref_z*1000]);
  if(opts.centres){
    a+=line([ref,[ref[0],ground]],BLUE,1.1,'stroke-dasharray="4 4" opacity=".58"');
    if(d.cop_x!==null){
      const cop=project([d.cop_x*1000,0,d.cop_z*1000]);
      a+=line([cop,[cop[0],ground+13]],INK,1)+diamond([cop[0],ground+13],5.8);
    }
  }
  // Same arrow scale in both projections, all frames and both modes.
  const unit=88/(-d.gravity_N);
  if(opts.weight)a+=arrow(ref,[ref[0],ref[1]+88],PURPLE,3.1);
  if(opts.forces)for(const s of SIDES){
    const l=s+'_',z=d[l+'cop_z'];
    if(z===null)continue;
    const start=project([1000*d[l+'cop_x'],0,1000*z]);
    const end=[start[0]+unit*(d[l+'Fx']*dx+d[l+'Fz']*dz),ground-unit*d[l+'Fy']];
    a+='<g opacity=".9">'+arrow(start,end,COLOUR[s],3.2)+dot(start,3.8,COLOUR[s],1.25,'white')+'</g>';
  }
  if(opts.centres)a+=dot(com,7.8,'none',2.4,BLUE)+dot(ref,4.8,GOLD,1.2,'#85551b');
  return a;
}

function footFigure(f,s){
  const k='.'+s,col=COLOUR[s],p=f.p;
  const names=['heel'+k,'foot'+k,'toe'+k,'toe'+k+'_end','calc'+k,'mid'+k,'fore'+k,...[1,2,3,4,5].flatMap(i=>footNames(i,k))];
  const z=names.map(n=>p[n][2]),y=names.map(n=>p[n][1]);
  const high=Math.max(...y),base=Math.max(0,Math.min(...y)-16);
  const scale=Math.min(275/(Math.max(...z)-Math.min(...z)),93/(high-base));
  const mid=(Math.min(...z)+Math.max(...z))*.5;
  const q=n=>[175+(p[n][2]-mid)*scale,125-(p[n][1]-base)*scale];
  const trace=(ns,c,w)=>line(ns.map(q),c,w);
  let b='<svg viewBox="0 0 350 158" role="img" aria-label="足部の側面拡大">';
  if(!base)b+=line([[16,125],[334,125]],'#a8bdc6',1.1);
  else b+=type(175,152,'遊脚中　床は図の下方',MUTE,11,'middle');
  const sole=['heel'+k,'toe'+k,'toe'+k+'_end'];
  b+=trace(sole,'#95a7ad',2)+trace(['heel'+k,'calc'+k],'#adc2c7',1.4)+trace(['toe'+k,'MTP1'+k],'#adc2c7',1.4)+trace(['toe'+k+'_end','tip1'+k],'#adc2c7',1.4);
  b+=trace(['foot'+k,'calc'+k,'mid'+k,'fore'+k],col,4);
  for(let i=5;i>0;i--){
    const route=['fore'+k,...footNames(i,k)];
    b+=trace(route,i===1?col:'#aec4c9',i===1?3.2:1.45);
    if(i===1)for(const n of route)b+=dot(q(n),3.6,'white',2,col);
  }
  for(const n of ['foot','calc','mid'])b+=dot(q(n+k),4.2,'white',2,col);
  for(const n of sole)b+=dot(q(n),3.2,Math.abs(p[n][1])<.01?col:'white',1.35,col);
  const M=q('MTP1'+k);
  const leaders=[[q('foot'+k),56,'足関節'],[M,254,'母趾 MP']];
  for(const [v,x,label] of leaders){
    b+=line([[x,22],[x,26],v],MUTE,.95,'stroke-dasharray="3 3"')+type(x,16,label,INK,12,'middle',650);
  }
  b+=dot(M,5.4,GOLD,2,INK);
  if(f.d[s+'_cop_z']!==null){
    const cx=175+(f.d[s+'_cop_z']*1000-mid)*scale;
    b+=diamond([cx,125],6)+type(cx,146,'CoP',INK,11,'middle',650);
  }
  return b+'</svg>';
}
