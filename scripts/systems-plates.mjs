import {ink,jade,gold,base,pine,pale,ochre,rule,hatch,many,at,group,rotate,
  path,line,box,oval,dot,arrow,cells,grid} from './plates.mjs';

// The same square port means a storage slot throughout this group.
const slot=(x,y,size,fill=base,color=jade)=>box(x,y,size,size,fill,color,3,2);

function runtime() {
  const plane=(y,fill,color)=>at(240,y,
    path('M-176 0L-20 -55L176 0L20 55Z',color,4,fill)+
    path('M-176 0v12L20 67L176 12V0L20 55Z',color,3,base)+line(20,55,20,67,color,3));
  return plane(226,pine,jade)+plane(157,pale,ink)+plane(86,base,jade)+
    group('matrix(1 .28 -1 .35 222 41)',cells(0,0,4,3,20,(x,y,c,r)=>
      slot(x,y,17,c===2&&r===1?gold:pine,c===2&&r===1?gold:jade)))+
    path('M242 73V86H323L352 105V235',gold,5)+arrow(352,213,352,249)+
    [105,174].map(y=>dot(352,y,8)).join('');
}

function strides() {
  // a[1,2], a.T[2,1] and the storage array all select offset six.
  const tile=(i,x,y,s)=>slot(x,y,s,i===6?gold:i>=4&&i<8?pine:base,i===6?gold:jade);
  return cells(61,47,4,3,37,(x,y,c,r)=>tile(r*4+c,x,y,33))+
    cells(311,30,3,4,37,(x,y,c,r)=>tile(c*4+r,x,y,33))+
    path('M151 101V189L256 224M364 120V189L256 224V243',gold,4,'none','6 7')+
    arrow(223,100,293,100,ink)+cells(44,244,12,1,33,(x,y,c)=>tile(c,x,y,29))+
    dot(151,101,5,base,gold)+dot(364,120,5,base,gold);
}

function dispatch() {
  const unit=(x,y,on)=>at(x,y,box(-40,-32,80,64,on?pine:pale,on?jade:rule,4,5)+
    cells(-25,-16,3,2,18,(x,y)=>slot(x,y,13,on?jade:base,on?jade:rule)));
  return path('M65 158H201Q236 158 236 121V84Q236 62 260 62H358M190 158H358',rule,5)+
    path('M65 158H201Q236 158 236 195V232Q236 254 260 254H343',jade,7)+
    dot(75,158,25,pine,jade,4)+dot(75,158,9,jade)+
    many(3,i=>unit(395,62+i*96,i===2))+
    oval(197,158,32,32,ink,4,base)+arrow(188,149,217,178,gold,6,15)+
    arrow(301,254,353,254);
}

function backward() {
  const node=(x,y,r,stroke,fill)=>dot(x,y,r,fill,stroke,4);
  return path('M75 160L170 65H280L403 160L280 255H170Z',rule,4)+
    many(2,i=>{
      const y=i?255:65;
      return node(280,y,26,jade,pine)+node(166,y,7,gold,gold)+arrow(379,i?179:141,306,i?237:83,jade)+
        arrow(251,y,166,y,gold,4+i*2)+arrow(166,y,97,i?181:139,gold,4+i*2)+
        many(i+2,k=>dot(222-17*k,y,6));
    })+node(403,160,34,ink,base)+path('M387 160h32M403 144v32',ink,5)+
    node(75,160,38,gold,ochre)+node(75,160,19,gold,base)+dot(75,160,8);
}

function streams() {
  return grid(50,52,380,216,10,3)+
    [0,1,2].map(i=>line(43,88+i*72,441,88+i*72,ink,3)).join('')+
    box(50,72,32,32,jade,jade)+box(88,72,38,32,pine,jade)+
    box(50,138,190,44,pine,jade,4)+box(126,210,114,44,hatch,ink)+
    box(240,210,76,44,jade,jade)+
    path('M126 44V276',rule,3,'none','5 7')+arrow(240,160,240,228)+dot(240,160,10)+
    arrow(396,232,449,232,ink,3,14);
}

function fusion() {
  const array=(x,y,hot)=>cells(x,y,1,5,26,(x,y)=>slot(x,y,22,hot?ochre:pine,hot?gold:jade));
  const ops=(y)=>many(3,i=>at(142+98*i,y,
    dot(0,0,26,base,ink,4)+path(['M-12 0H12M0 -12V12','M-13 8H0L13 -10','M-9 -9L9 9M-9 9L9 -9'][i],ink,4)));
  return line(60,83,419,83,jade,5)+array(45,21)+array(410,21)+
    array(180,21,true)+array(278,21,true)+ops(83)+
    box(95,189,290,90,pale,jade,4,40)+arrow(67,234,406,234,jade)+
    array(45,172)+array(410,172)+ops(234)+
    path('M162 158L176 172L190 158M290 158L304 172L318 158',gold,4);
}

function contract() {
  const port=(x,y,n)=>many(n,k=>box(x+32*k,y,24,24,k===n-1?ochre:pine,k===n-1?gold:jade));
  return path('M44 58H158L187 87V259H44Z',ink,4,pale)+path('M158 58V87H187',ink,4)+
    port(68,105,3)+path('M69 154H160M69 172H131M69 190H150',jade,4)+
    path('M70 216l12 12 22-25',gold,5)+
    path('M188 158H248M248 84V232',ink,4)+dot(248,158,8,jade)+
    many(2,i=>at(0,84+i*148,arrow(248,0,301,0,ink,4)+
      box(305,-49,130,98,base,jade,4,6)+port(325,-28,3)+
      (i?box(325,10,87,22,hatch,ink):path('M332 12l-10 9 10 9M362 8l-11 24M382 12l10 9-10 9',ink,4))));
}

function tail() {
  return cells(51,58,8,3,48,(x,y,c,r)=>{
    const end=r===2;
    return slot(x,y,39,end?(c?hatch:gold):pine,end?(c?rule:gold):jade)+
      (end&&c?'':dot(x+19.5,y+19.5,6,end?base:jade,'none'));
  })+path('M51 214v14H91V214M106 214V228H427V214',ink,3)+
    arrow(70,277,70,232)+line(127,266,405,266,rule,3,'7 9');
}

function reallocate() {
  return cells(174,52,4,1,47,(x,y)=>slot(x,y,40,hatch,rule))+
    many(4,i=>arrow(194+i*47,111,102+i*47,213,jade,4,14))+
    cells(82,226,7,1,47,(x,y,i)=>slot(x,y,40,i<4?pine:base,i<4?jade:rule))+
    dot(63,72,14,ochre,gold,4)+arrow(79,72,169,72)+
    path('M183 61l22 22M205 61l-22 22',gold,5);
}

function chip() {
  const leads=many(4,i=>rotate(90*i,158,161,many(8,k=>
    line(83+21*k,54,83+21*k,29,jade,6))));
  return leads+box(51,54,214,214,pale,ink,5,10)+box(75,78,166,166,base,jade,3)+
    cells(87,90,4,4,37,(x,y,c,r)=>slot(x,y,31,c===3&&r===2?gold:(r+c)%3?pine:hatch,jade))+
    dot(85,238,4,ink,'none')+path('M214 179H304L330 155H444',gold,4)+
    path('M308 90H326V61H349V90H372V61H395V90H418V61H441',ink,4)+
    path('M308 218H351V248H396V218H441',jade,5)+
    line(395,46,395,275,gold,3,'5 7')+dot(395,218,9);
}

function processor() {
  return many(2,i=>at(56+i*207,66,
    box(0,0,166,166,pale,ink,4,6)+
    cells(12,12,7,7,21,(x,y,c,r)=>{
      const used=!i||(r*5+c*3)%9<2;
      return slot(x,y,15,used?(i?gold:jade):base,used?(i?gold:jade):rule);
    })+many(6,k=>line(21+k*25,169,21+k*25,193,ink,3))))+
    line(36,260,443,260,ink,4)+many(3,i=>line(225,132+27*i,260,132+27*i,jade,4));
}

function stopwatch() {
  return path('M279 91l26-29 20 17-27 30M168 60V32H208V60',ink,4,pine)+
    box(158,21,60,18,jade,jade,4,4)+dot(188,175,120,base,ink,6)+
    path('M188 175V71A104 104 0 0 1 282 130Z','none',0,ochre)+
    many(40,i=>rotate(9*i,188,175,line(188,70,188,i%5?76:86,ink,i%5?2:4)))+
    arrow(188,175,272,134,gold,6)+dot(188,175,11,ink)+
    path('M54 136H98M34 152H89M44 168H75',rule,3)+
    box(257,181,182,84,base,base,7)+
    cells(264,187,5,2,35,(x,y,c,r)=>slot(x,y,26,(r+c)%2?pine:jade));
}

function workingSet() {
  const computer=(x,y,w,h,fill)=>at(x,y,
    path(`M0 0l32 -24h${w}l-32 24Z`,ink,3,base)+
    path(`M${w} 0l32 -24v${h}l-32 24Z`,ink,3,pine)+box(0,0,w,h,fill,ink,4,7)+
    many(4,j=>many(11,i=>dot(11+i*11,10+j*10,2.5,jade,'none')))+
    dot(w-17,h-15,5,gold,'none'));
  return computer(48,91,153,90,pale)+computer(251,112,150,69,base)+
    path('M129 193V210H325V193M227 210V231',ink,3)+
    cells(53,232,12,1,32,(x,y,i)=>slot(x,y,27,i<7?jade:i<10?ochre:hatch,i<7?jade:i<10?gold:rule));
}

function policyVersions() {
  const rejected=path('M0 0C48 -26 22 -96 90 -96',gold,5)+
    at(90,-96,dot(0,0,22,ochre,gold,4)+path('M-8 -8L8 8M-8 8L8 -8',gold,5));
  return many(2,i=>at(60+180*i,160,rejected))+
    path('M60 160C116 186 90 256 158 256H322C390 256 364 186 420 160',jade,6)+
    dot(240,256,24,pine,jade,4)+path('M229 256l8 8 15 -17',jade,5)+
    line(60,160,420,160,jade,7)+
    many(3,i=>at(60+180*i,160,dot(0,0,19,base,jade,5)+dot(0,0,8,jade,'none')));
}

function tensorStack() {
  return many(3,i=>at(240,224-i*63,group('matrix(1 .34 -1 .34 0 -55)',
    box(0,0,162,162,base,ink,5)+cells(6,6,5,5,30,(x,y,c,r)=>
      slot(x,y,28,c===3&&r===1?gold:i===2?pine:pale,c===3&&r===1?gold:jade)))))+
    path('M300 94L392 125V255',gold,5)+arrow(392,200,392,266)+
    many(3,i=>dot(392,125+63*i,7));
}

export const systems={
  'pytorch-01-what-is-pytorch':runtime,
  'pytorch-02-tensor-strides-storage':strides,
  'pytorch-03-operator-dispatch':dispatch,
  'pytorch-04-autograd-engine':backward,
  'pytorch-05-cuda-streams-timing':streams,
  'pytorch-06-compile-and-codegen':fusion,
  'pytorch-07-operator-schema-and-codegen':contract,
  'cuda-rust-two-tracks-blog':tail,
  'rust-vs-cpp-blog':reallocate,
  'learning-chip':chip,
  'parallel-libraries-dense-sparse':processor,
  'benchmark-with-evidence':stopwatch,
  'dgx-spark-vs-mac-studio-local-llm':workingSet,
  'heuristic-learning':policyVersions,
  'series-pytorch-internals':tensorStack,
};
