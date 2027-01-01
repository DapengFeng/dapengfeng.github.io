import {ink,jade,gold,base,pine,pale,ochre,rule,hatch,many,at,rotate,
  path,line,box,oval,dot,arrow,grid,poly,sample} from './plates.mjs';

function wheel(x,y,r) {
  return dot(x,y,r,base,ink,4)+dot(x,y,r*.71,pale,jade,3)+
    many(8,k=>rotate(k*45,x,y,line(x,y,x+r*.64,y,rule,3)))+dot(x,y,r*.19,jade,base);
}

function launch() {
  return path('M46 221H437',rule,3)+
    path('M48 179L40 130L94 126L144 99Q178 83 238 92L323 133Q401 142 426 169L434 192H51Z',ink,4,pine)+
    path('M120 130L160 102Q185 94 232 100L295 132Z',jade,3,base)+
    path('M192 99L197 130M197 140L203 181H280L289 135M290 169L403 151M65 148H116',jade,3)+
    path('M382 157L401 162L421 176L393 171Z',ink,2,ink)+
    wheel(118,184,37)+wheel(353,184,37)+
    arrow(117,238,212,238)+arrow(353,238,448,238)+
    arrow(239,52,408,52,ink)+dot(239,52,7,ink)+
    path('M36 96H94M54 79H130M91 62H148',rule,3);
}

function gearing() {
  const gear=(x,y,r,count)=>at(x,y,
    many(count,i=>rotate(i*360/count,0,0,box(-7,-r-8,14,16,pine,jade,3)))+
    dot(0,0,r,pine,jade,4)+dot(0,0,r-12,base,jade,3)+
    many(6,i=>rotate(i*60,0,0,line(0,0,0,r-14,jade,5)))+dot(0,0,11,ochre,gold,3));
  return box(33,91,96,142,pale,ink,4,6)+box(64,79,34,12,ink,ink)+
    many(4,i=>box(45,106+30*i,72,22,i===0?hatch:pine,jade,2))+
    path('M129 158H158V99H191',gold,5)+gear(213,158,45,12)+
    rotate(7.5,352,158,gear(352,158,83,24))+
    path('M175 85A83 83 0 0 1 254 86M301 260A113 113 0 0 0 407 258',gold,4)+
    arrow(240,80,261,90,gold,4,14)+arrow(395,264,421,250,gold,4,14);
}

function braking() {
  // An 8 kN circle, with 6 kN used laterally.
  const r=118,x=293,y=163,b=x+.75*r,a=y-Math.sqrt(r*r-(b-x)**2);
  return box(58,70,78,185,pale,ink,4,22)+
    many(7,i=>at(65,82+i*24,path('M0 0L23 12M63 0L40 12',rule,4)))+
    path('M92 82V244M103 82V244',rule,3)+
    box(55,140,84,46,pine,jade,4,5)+
    line(140,y,x,y,rule,2,'5 6')+oval(x,y,r,r,jade,4,pale)+
    line(x-r-11,y,x+r+11,y,rule,3)+line(x,y-r-11,x,y+r+11,rule,3)+
    path(`M${x} ${y}H${b}V${a}Z`,jade,3,pine)+path(`M${b-14} ${y}v-14h14`,ink,3)+
    arrow(x,y,b,a,gold,5)+dot(x,y,6,ink)+dot(b,a,8);
}

function thruster() {
  return path('M71 104H189Q236 104 236 147H270V173H236Q236 216 189 216H71C17 216 17 104 71 104Z',ink,4,pale)+
    oval(78,160,27,56,jade,3)+oval(187,160,27,56,jade,3)+
    many(20,i=>dot(78+(i%5)*26+(i*7)%11,122+Math.floor(i/5)*22+(i*13)%11,3+i%3,jade,'none'))+
    box(250,133,33,54,pine,jade,4,4)+
    path('M283 133Q305 157 324 139L371 108V212L324 181Q305 163 283 187Z',ink,4,hatch)+
    path('M283 146Q305 164 324 151L371 125V195L324 169Q305 156 283 174Z',gold,3,ochre)+
    many(5,i=>line(360,145+i*7,453-Math.abs(i-2)*10,112+i*24,gold,3))+
    arrow(192,69,54,69,jade)+arrow(227,255,360,255,gold);
}

function yaw() {
  const x=335,y=158;
  return path('M67 57Q114 14 161 57L181 129V243L155 268H73L47 243V129Z',ink,4,pale)+
    path('M63 131L84 82Q114 72 144 82L165 131L150 147H78ZM75 204H153L159 234H69Z',jade,3,pine)+
    many(4,i=>box(i%2?169:38,i<2?85:206,20,43,pine,jade,4,5))+
    arrow(48,206,48,137)+arrow(179,206,179,174)+
    path('M87 183A35 35 0 0 1 141 183',gold,4)+arrow(133,175,146,188,gold,3,11)+
    path('M335 39L447 158L335 277L223 158Z',jade,4,pine)+
    line(212,y,457,y,rule,3)+line(x,29,x,287,rule,3)+
    line(401,110,401,207,gold,5)+dot(401,110,7)+dot(401,207,7)+dot(401,y,7,ink);
}

function heat() {
  // End-of-pulse model from thermal-accumulation, one impulse every 20 seconds.
  let rise=0;
  const peaks=[];
  const points=[[47,270]];
  for(let i=0;i<9;i++){
    const x=60+43*i;
    rise+=5;
    peaks.push([x,270-9*rise]);
    for(let s=0;s<=20;s++) points.push([x+s*2.15,270-9*rise*Math.exp(-s/120)]);
    rise*=Math.exp(-20/120);
  }
  return grid(60,45,387,225,9,5)+path('M43 32V270H449',ink,3)+
    line(44,90,449,90,gold,4,'8 10')+poly(points,jade,5)+
    peaks.map(([x,y],i)=>dot(x,y,7,i<5?jade:gold)).join('')+
    oval(...peaks[5],17,17,gold,3);
}

function ice() {
  const sensors=many(7,i=>at(67+i*57,0,
    line(0,58,0,275,rule,2)+many(7,j=>{
      const y=79+31*j, offset=y-(286-i*35);
      const close=Math.abs(offset)<22;
      return dot(0,y,close?9:5,close?gold:pine,close?base:jade,2);
    })));
  return path('M35 55L128 32H437L362 55ZM35 55H441V284H35Z',rule,2,pale)+
    sensors+path('M67 182L233 176L170 264M124 136L290 141L227 229M181 102L347 105L284 194',jade,3,'none','7 8')+
    arrow(51,289,447,43,gold,5,20);
}

function waves() {
  const wave=t=>Math.sin(4*Math.PI*t),points=(y,f)=>sample(180,t=>[43+394*t,y-32*f(t)]);
  return [66,156,251].map(y=>line(35,y,446,y,rule,2)).join('')+
    poly(points(66,wave),jade,5)+poly(points(156,t=>wave(t+.125)),ink,5)+
    poly(points(251,t=>wave(t)+wave(t+.125)),gold,6)+
    line(264,25,264,296,rule,3,'5 7')+
    [[66,jade],[156,ink],[251,gold]].map(([y,c],i)=>dot(264,y-32*Math.SQRT1_2*(i===2?2:1),8,c)).join('');
}

function vision() {
  return path('M53 110H138L128 210Q94 221 63 210Z','#ed8560',4,'#743927')+
    oval(95,110,42,10,'#ed8560',4,base)+path('M60 133Q12 120 39 170Q44 180 60 184','#ed8560',6)+
    path('M417 193Q421 222 454 238L441 254Q403 231 386 219',ink,4,pine)+
    path('M230 97A102 102 0 1 1 230 223Q174 160 230 97Z',ink,4,pale)+
    path('M337 70A90 90 0 0 1 349 245',jade,8)+
    oval(253,160,23,56,jade,3,pine)+
    path('M225 113L229 148M225 207L229 172',ink,6)+
    path('M137 110L252 160L390 217',gold,3)+path('M128 210L252 160L390 103',jade,3)+
    dot(390,217,7)+dot(390,103,7,jade);
}

function binding() {
  const pattern=(x,y,on)=>at(x,y,
    oval(0,0,59,39,rule,3,pale)+many(8,i=>{
      const a=i*Math.PI/4;
      return dot(39*Math.cos(a),23*Math.sin(a),7,on.includes(i)?jade:rule,base,2);
    }));
  return pattern(91,65,[0,3,5])+pattern(91,160,[2,4,6])+pattern(91,255,[1,6,7])+
    path('M150 65C227 65 194 160 262 160M150 255C227 255 194 160 262 160M150 160H262',jade,4)+
    path('M278 261C382 273 462 175 416 86C368 5 232 42 239 134Q242 200 308 196Q355 187 342 145Q329 116 302 137',ink,5)+
    path('M278 261Q378 222 376 137C374 51 239 77 276 159Q303 187 302 137',gold,5)+
    [[276,159],[325,91],[365,190],[319,240],[414,182],[379,55]].map(p=>dot(...p,10)).join('');
}

function spikeTiming() {
  const response=(sign)=>poly(sample(80,t=>[240+185*t*sign,160-114*Math.exp(-4*t)*sign]),sign>0?jade:gold,6);
  return grid(55,46,370,228,8,6)+path('M34 160H447M240 29V291',ink,3)+
    response(1)+response(-1)+dot(240,46,8,jade)+dot(240,274,8)+
    many(2,i=>at(64+i*244,61+i*151,
      path('M0 0H110M0 37H110',rule,2)+
      line(i?24:73,0,i?24:73,-23,jade,5)+line(i?73:24,37,i?73:24,14,gold,5)));
}

function windTunnel() {
  return many(7,i=>{
    const y=58+i*26;
    return path(`M32 ${y}C167 ${y} 144 ${y-36} 225 ${y-36}S328 ${y} 448 ${y}`,i%2?rule:jade,2);
  })+path('M95 190L124 133L205 111L257 93L314 111L384 171V210L313 226L104 213Z',ink,4,base)+
    path('M157 147L218 117L252 103L305 116L324 141L272 162Z',jade,4,pine)+
    path('M95 190L257 210L384 171M257 210L272 162M124 133L157 147M324 141L358 158',ink,3)+
    oval(148,201,27,37,ink,5,base)+oval(148,201,16,24,jade,3)+
    oval(311,217,31,41,ink,5,base)+oval(311,217,19,26,jade,3)+
    arrow(321,76,432,76,gold)+arrow(130,269,48,269,gold)+arrow(294,269,210,269,gold);
}

function scan() {
  const pts=[[69,239],[85,106],[225,52],[359,105],[395,246],[229,274],[171,156],[276,130]];
  return many(6,i=>poly([pts[i],pts[(i+1)%6],pts[i%2+6]],rule,2))+
    many(42,i=>{
      const a=i*2.4,r=17*Math.sqrt(i);
      return rotate(a*57,229+r*Math.cos(a),159+r*.75*Math.sin(a),
        oval(229+r*Math.cos(a),159+r*.75*Math.sin(a),14+i%7,6,jade,2,pine));
    })+pts.slice(0,6).map(([x,y],i)=>at(x,y,rotate(60*i-45,0,0,
      path('M0 0L-24 -29H24ZM-24 -29L-16 -40H31L24 -29M0 0L31 -40',i%2?gold:ink,3,base)+dot(0,0,5)))).join('');
}

function conversation() {
  const speaker='M141 41H194A82 82 0 0 1 194 205H137L75 237L88 189A82 82 0 0 1 141 41Z';
  const listener='M286 115H339A82 82 0 0 1 392 263L405 300L343 279H286A82 82 0 0 1 286 115Z';
  const wave=[7,19,11,36,24,44,16,23,8];
  return path(speaker,gold,5,ochre)+path(listener,jade,5,pale)+
    path('M276 116A82 82 0 0 1 204 204',gold,5)+
    wave.map((h,i)=>line(94+13*i,123-h,94+13*i,123+h,ink,6)).join('')+
    many(3,i=>dot(289+i*32,197,9,jade,'none'));
}

export const science={
  'listening-in-conversation':conversation,
  'tesla-roadster-2-physics':launch,
  'roadster-02-battery-to-wheel-power':gearing,
  'roadster-03-four-contact-patches':braking,
  'roadster-04-cold-gas-impulse':thruster,
  'roadster-05-force-allocation':yaw,
  'roadster-06-thermal-repeatability':heat,
  'icecube-neutrinos-nobel-2026':ice,
  'waves-and-phase':waves,
  'human-visual-system':vision,
  'human-memory-systems':binding,
  spike_notes:spikeTiming,
  'series-roadster-engineering':windTunnel,
  cartgs:scan,
};
