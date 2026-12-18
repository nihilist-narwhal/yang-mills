"""Build proof-map.pdf with ReportLab and the system DejaVu fonts."""
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
for font,fn in [('R','Sans'),('B','Sans-Bold'),('S','Serif'),('M','SansMono')]:
    pdfmetrics.registerFont(TTFont(font, '/usr/share/fonts/truetype/dejavu/DejaVu'+fn+'.ttf'))
W,H=660,894
c=canvas.Canvas('proof-map.pdf',pagesize=(W,H),invariant=1)
c.setTitle('Yang–Mills existence and mass gap | Proof map')
c.setAuthor('Yang–Mills research notes')
ink='#142D40'; sub='#40576B'; teal='#006B69'; bg='#F8F8F3'; line='#BAC7C7'; pale='#E4EEED'; red='#A13330'; ochre='#895409'; white='#FFFFFF'
def box(x,y,w,h,col,rad=0):
    c.setFillColor(HexColor(col))
    c.roundRect(x,H-y-h,w,h,rad,stroke=0,fill=1)
def txt(x,y,s,sz=11,f='R',col=ink,a='l',width=None):
    tw=pdfmetrics.stringWidth(s,f,sz)
    if width and tw>width: print('LONG',round(tw,1),width,s)
    c.setFillColor(HexColor(col));c.setFont(f,sz)
    {'l':c.drawString,'c':c.drawCentredString,'r':c.drawRightString}[a](x,H-y,s)
def row(x,y,lines,w,sz=11,dy=16,col=sub):
    for i,s in enumerate(lines):txt(x,y+i*dy,s,sz,'R',col,width=w)
def ln(x,y,x1,y1,col=line,lw=1):
    c.setLineWidth(lw); c.setStrokeColor(HexColor(col)); c.line(x,H-y,x1,H-y1)
def circle(x,y,r,col):
    c.setFillColor(HexColor(col));c.circle(x,H-y,r,stroke=0,fill=1)
def arrow(x,y,x1,y1):
    ln(x,y,x1,y1,teal,1.15)
    ln(x1,y1,x1-4,y1-5,teal);ln(x1,y1,x1+4,y1-5,teal)
def badge(x,y,status):
    col,bgc={'OPEN':(red,'#FCE6DE'),'CONDITIONAL':(ochre,'#FDECB9'),'ESTABLISHED':(teal,'#CEF0E3'),'CONTROL':(sub,'#E1E8EB'),'COMPARISON':(teal,'#CEF0E3')}[status]
    w=pdfmetrics.stringWidth(status,'B',8)+18
    box(x-w,y-12,w,17,bgc,4);txt(x-w/2,y,status,8,'B',col,'c')
def link(x,y,s,url):
    txt(x,y,s,9,'B',teal)
    w=pdfmetrics.stringWidth(s,'B',9);ln(x,y+3,x+w,y+3,teal,.45)
    c.linkURL(url,(x,H-y-4,x+w,H-y+10),relative=0,thickness=0)
def page(n,title,subt):
    box(0,0,W,H,bg)
    txt(36,34,'MATHEMATICAL PHYSICS     /     YANG–MILLS',9,'M',teal)
    txt(624,34,'PROOF MAP     %02d / 34'%n,9,'M',sub,'r')
    ln(36,45,624,45)
    txt(36,87,title,28,'S')
    txt(36,112,subt,11,'R',sub,width=588)
    ln(36,851,624,851)
    link(36,871,'Official problem  /  Jaffe & Witten, §§3–5','https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf#page=6')
    link(411,871,'Research notes  /  Proofs and sources','https://github.com/nihilist-narwhal/yang-mills/blob/codex/yang-mills-recon/proof-map.md')
def cap(y,s):
    txt(36,y,s,10,'B',teal)
page(1,'What a proof must establish','For every compact simple gauge group G, both obligations must hold in the same theory.')
box(36,133,588,66,ink,9)
txt(54,157,'THE MILLENNIUM PROBLEM',9,'B','#89DAD0')
txt(54,183,'Nontrivial 4D Yang–Mills theory  +  finite positive gap',16,'B',white,width=545)
ln(330,199,330,213,teal);ln(180,213,480,213,teal)
for x in [180,480]:arrow(x,213,x,228)
for x,title,lines in [
 (36,'1    Candidate construction',['Build the physical Hilbert space, vacuum,','local fields and relativistic dynamics. Verify','the axioms and Yang–Mills short-distance','behavior. Check the gauge group coverage.']),
 (336,'2    Exclude soft excitations',['Normalize the vacuum energy to zero.','Show some positive energy exists and','exclude the whole interval (0, Δ) for one','Δ > 0 across all physical excitations.'])]:
    box(x,232,288,130,white,7)
    txt(x+14,255,title,13,'B',ink,width=263);row(x+14,279,lines,264,10.8,17)
badge(309,347,'CONDITIONAL');badge(609,347,'OPEN')
cap(388,'EQUIVALENT GAP TESTS    /    Choose one after construction')
txt(36,408,'These are exact translations of obligation 2. Each still needs a Yang–Mills proof.',10.8,'R',sub)
for j,(name,desc) in enumerate([
('Energy','Every unit vector orthogonal to the vacuum has energy ≥ Δ.'),
('Transfer','One fixed time step contracts the excited sector uniformly.'),
('Correlations','After vacuum subtraction, a total family has a common exponential rate.'),
('Three readings','Two successive drops obey one matrix inequality. See page 2.')]):
    y=421+29*j
    if j%2==0:box(36,y,588,29,pale)
    txt(47,y+19,name,10.6,'B')
    txt(183,y+19,desc,10.6,width=436)
cap(568,'RESEARCH ROUTES    /    What is missing')
for i,(label,desc,st) in enumerate([
('Direct matrix test',['Prove positivity for all finite spans after reconstruction.','On two moving cuts this compares consecutive net losses.'],'OPEN'),
('Fixed far slice',['Prove a common positive loss rate along one trajectory.','The reduction uses bounded probes and reconstruction.'],'OPEN'),
('Time window',['Bound how quickly noisy SU(2) links reveal a signal.','Weak and strong observations are controlled separately.'],'OPEN'),
('Visibility',['Prove a lower bound on how much signal translated','probes capture. This is another sufficient route.'],'OPEN')]):
    y=582+53*i
    ln(36,y,624,y)
    txt(36,y+18,label,11,'B');badge(614,y+19,st)
    row(186,y+18,desc,337,10.2,15)
box(36,797,588,42,'#F4EAD5',6)
row(48,814,['What is extra? Confinement and an isolated particle are separate questions. A finite-box','gap, a few massive channels or a construction for SU(2) alone cannot settle the problem.'],562,10.4,14,ink)
c.showPage()
page(2,'Three readings, one exact test','Fix a physical time b > 0. Prepare a state v with smeared, gauge-invariant observables.')
box(36,132,588,143,ink,8)
txt(54,157,'RAW EUCLIDEAN CORRELATION',9,'B','#89DAD0')
txt(606,157,'C(t) = ⟨v, exp(−tH) v⟩',12,'R',white,'r')
for j,(x,name) in enumerate([(105,'C(0)'),(330,'C(b)'),(555,'C(2b)')]):
    if j<2: ln(x+8,193,x+217,193,'#78C6BD',1.4)
    circle(x,193,5,'#9CE6D9')
    txt(x,181,name,12.5,'B',white,'c')
for x,label in [(217,'First drop D₀'),(442,'Second drop D₁')]:
    txt(x,214,label,10.5,'R','#C0E7E5','c')
txt(330,246,'Require D₁ ≤ q D₀ for a single 0 < q < 1.',15,'B',white,'c')
txt(330,263,'Test every finite linear combination of probes whose span is dense.',10.5,'R',white,'c')
cap(303,'WHY IT WORKS')
row(36,324,['An excitation of energy E is multiplied by x = exp(−bE). Its contribution per unit spectral','weight to qD₀ − D₁ is (1 − x)(q − x). The vacuum cancels. A negative sign detects a soft mode.'],588,11,17)
box(36,358,588,142,white,6)
txt(55,381,'Sign of the test on a single energy',11,'B')
txt(603,381,'Example q = 1/2',10,'R',sub,'r')
for a,b,col in [(67,323,'#FAE1D9'),(323,590,'#D7EEE9')]:
    box(a,400,b-a,35,col)
txt(194,422,'Negative • excluded',11,'B',red,'c')
txt(457,422,'Positive • allowed',11,'B',teal,'c')
ln(67,440,590,440,ink)
for x in (67,323):
    ln(x,435,x,447,ink,1.2);circle(x,440,3,ink)
txt(67,462,'0',11,'B',ink,'c');txt(323,462,'Δ = −log(q) / b',11,'B',ink,'c')
txt(590,462,'Energy E  →',10,'R',sub,'r')
txt(67,481,'Vacuum',9,'R',sub);txt(323,481,'Zero at the threshold too',9,'R',sub,'c')
cap(529,'WHY INDIVIDUAL PROBES CAN MISS A SOFT MODE')
row(36,551,['Take two orthogonal unit modes h and ℓ with transfer factors 0.25 and 0.99. Each probe','h ± 0.1ℓ is dominated by the fast mode. Subtracting the probes cancels it exactly.'],588,11,17)
for j,(s,z) in enumerate([('Probe  +',.25009865),('Probe  −',.25009865),('Difference',.99)]):
    y=590+j*29
    txt(36,y+12,s,10.8,'B')
    box(151,y,385,14,'#E5E7E7',2);box(151,y,385*z,14,teal if j<2 else red,2)
    txt(620,y+12,('%.4f'%z),11,'M',ink,'r')
ln(343.5,582,343.5,665,ink,1)
txt(343.5,680,'q = 0.5',9,'B',ink,'c')
txt(151,680,'Ratio D₁ / D₀',9,'R',sub)
box(36,700,588,133,pale,7)
txt(50,725,'What would close the gap argument?',13,'B',ink)
row(50,747,['For every finite list, form the three correlation matrices G₀, G₁ and G₂. Prove that','q(G₀ − G₁) − (G₁ − G₂) is positive semidefinite with the same q for every list.','A nonzero first drop for some state rules out an empty excitation sector. The spectral','theorem then gives a lower bound −log(q)/b. Finite numerical tests cannot certify it.'],560,10.9,18,ink)
c.showPage()
page(3,'How could a signal survive?','Seven tests of a persistent prediction in the SU(2) campaign. The physical mass gap remains open.')
box(36,133,588,67,ink,8)
txt(52,155,'WHAT A ZERO GAP WOULD ALLOW',9,'B','#89DAD0')
row(52,175,['With the reconstruction assumptions, a signal could persist across a physical window','and be read with arbitrarily small mean-square error in units of the squared mesh.'],555,11,15,white)
cap(228,'WHAT THE TESTS EXCLUDE')
for i,(label,desc,st) in enumerate([
('01   Noise cost',['At high precision the residual measures slow modes of the','stochastic generator. The physical Hamiltonian is separate.'],'COMPARISON'),
('02   Scalar control',['An SU(2) link model with a different action passes both noise','endpoints and still has a gapless scalar limit.'],'CONTROL'),
('03   Local sums',['Under source estimates, even sums over the whole window','fail for bounded polynomial degree and fixed lattice range.'],'CONDITIONAL'),
('04   Hidden sign',['A second model defeats every fixed-range additive test.','A sum of strings joining distant sites recovers the mode.'],'CONTROL'),
('05   One thin path',['Wilson link randomness suppresses a single long transport','along a path of distinct edges in the future.'],'ESTABLISHED'),
('06   Path bundles',['Arbitrary overlap is possible. The bound depends on the','number of links used per section and the crossing degree.'],'ESTABLISHED'),
('07   Distant loops',['Products of any fixed number of well-separated plaquettes','are excluded under interior source estimates.'],'CONDITIONAL')]):
    y=242+i*50
    ln(36,y,624,y)
    txt(36,y+19,label,10.8,'B')
    row(174,y+18,desc,350,10.2,15)
    badge(620,y+19,st)
box(36,600,588,152,pale,8)
txt(50,623,'A finite test can be misleading',12.8,'B')
txt(50,643,'Variance explained by nearest-neighbor readings in the hidden-sign control',10,'R',sub)
for j,(n,z) in enumerate([(8,.987458),(256,.947151),(4096,.916664)]):
    y=658+22*j
    txt(50,y+10,'N = %4d'%n,10,'M')
    box(123,y,400,12,'#CFDAD9',2)
    box(123,y,400*z,12,teal,2)
    txt(601,y+10,'%.2f%%'%(100*z),10,'M',ink,'r')
txt(50,738,'The fraction tends to zero logarithmically. N is the side length of the four-dimensional grid.',10,'R',sub,width=552)
box(36,764,588,70,'#F4EAD5',6)
txt(50,785,'Still open',11.5,'B')
badge(612,785,'OPEN')
row(50,805,['Can a collective signal survive in wide networks, in clusters at intermediate distances,','or in observables whose degree grows as the mesh shrinks?'],545,10.4,15,ink)
c.showPage()

page(4,'What can a detour recover?','The same physical question in a gapless comparison model and in the SU(2) Wilson lattice.')
box(36,133,588,80,ink,8)
txt(52,155,'THE TEST',9,'B','#89DAD0')
row(52,176,['A long path loses orientation. Can a decoder keep sending it by choosing a short','alternative at each step? The answer depends on what crosses each section.'],555,11,16,white)
cap(242,'01     FREE CURVATURE WITH HIDDEN SIGNS')
badge(622,242,'CONTROL')
box(36,260,588,100,pale,7)
for i in range(8):
    x=74+i*73
    for y in (282,334):
        ln(x,y,x,308,line,1)
        if i<7: ln(x,y,x+73,y,line,1)
        circle(x,y,2.7,sub)
    if i<7 and i not in (2,5):
        ln(x,308,x+73,308,teal,2.5)
    if i in (2,5):
        y=282 if i==2 else 334
        ln(x,308,x,y,teal,2.5)
        ln(x,y,x+73,y,teal,2.5)
        ln(x+73,y,x+73,308,teal,2.5)
        for z in (x,x+73): circle(z,y,3.6,teal)
        for dy in (-5,5):ln(x+31,308+dy,x+41,308-dy,red,1.8)
    circle(x,308,4,teal)
row(36,382,['Two detours are drawn. In four dimensions each edge has six alternatives of length three.','A surviving route gives an exact sign. The collective mode evades every fixed degree of','polynomial measurement, yet a decoder whose complexity grows can recover it.'],588,11,17)
cap(455,'02     ONE ORDERED SU(2) TRANSPORT')
badge(622,455,'ESTABLISHED')
row(36,480,['Condition on the other links and all within-section relative rotations. Even an adaptive','choice based on these labels leaves continuous angular uncertainty in each section.'],588,11,17)
box(36,518,588,67,pale,7)
txt(52,540,'For n independent sections of at most M links each',10,'B',teal)
txt(52,565,'Distance to Haar  ≤  C (1 + βM)^(3/2) exp[−c (n − 2) / (1 + βM)]',13,'S',ink,width=552)
row(36,610,['The bound is for the density in supremum norm. It allows nonlinear equivariant selection','and any harmonic of the ordered product. No continuum construction estimate is used.'],588,11,17)
box(36,656,588,126,'#F4EAD5',7)
txt(52,681,'03     TWO PATHS AND THE REMAINING INFORMATION',10,'B',ochre)
badge(609,681,'OPEN')
txt(52,710,'Two paths can also mix jointly.',15,'S',ink)
row(52,734,['This holds with high probability for distinct choices through bounded sections in','fixed order. The proof reveals relative rotations within each section. How much of','a persistent signal could those rotations carry on their own?'],552,10.6,16,ink)
base='https://github.com/nihilist-narwhal/yang-mills/blob/main/'
link(36,815,'Comparison model and proof',base+'joint.md')
link(408,815,'Continuous rotation estimate',base+'rotations.md')
c.showPage()

page(5,'Where can the signal hide?','In SU(2), relative orientations measured across an entire spatial slice can encode almost all of it.')
box(36,133,588,72,ink,8)
txt(52,154,'THE READINGS',9,'B','#89DAD0')
row(52,175,['At each spatial edge, compare five paths joining its endpoints. Their pairwise inner','products are traces of loops with just four or six links. Repeat in all three directions.'],555,11,16,white)
cap(237,'01     OVERLAPPING LOCAL FRAMES')
badge(620,237,'ESTABLISHED')
box(36,256,246,148,pale,8)
for dx,dy,color in [(0,-51,teal),(0,51,teal),(36,-24,sub),(-36,24,sub)]:
    ln(100,330,100+dx,330+dy,color,1.5)
    ln(100+dx,330+dy,218+dx,330+dy,color,1.5)
    ln(218+dx,330+dy,218,330,color,1.5)
    for x in (100,218):circle(x+dx,330+dy,2.6,color)
ln(100,330,218,330,ink,3)
for x in (100,218):circle(x,330,4,ink)
txt(111,345,'x',10,'B',ink,'c')
txt(207,345,'y',10,'B',ink,'c')
txt(301,275,'One direct edge, four detours',13,'B',ink)
row(301,299,['The local measurements determine color frames','up to reflection. Closing a loop resolves their','handedness. On a periodic spatial lattice only','three winding signs remain undetermined.'],320,11,17)
txt(301,382,'This holds almost surely at finite coupling.',10,'B',teal)
cap(442,'02     HOW MUCH CAN THREE SIGNS EXPLAIN?')
badge(620,442,'ESTABLISHED')
row(36,466,['For a probe bounded by one and supported in the first k steps, average over m consecutive','positions of the remote cut. The cost of omitting the signs satisfies'],588,11,17)
box(36,501,588,55,pale,7)
txt(330,535,'Mean squared change in prediction  ≤  16 log(8) k / m',14,'S',ink,'c')
cap(594,'03     THE PHYSICAL LIMIT')
badge(620,594,'CONDITIONAL')
row(36,620,['Under reconstruction and bounded invariant approximation hypotheses, the short-loop','arrays on two slices retain the full spectral decay rate. The pin is sampled once and held','fixed. Sufficiently fine rounding uses only logarithmically many bits per local scalar.'],588,11,17)
box(36,691,588,96,'#F4EAD5',7)
txt(52,715,'What still needs proof',12,'B',ochre)
badge(609,715,'OPEN')
row(52,741,['A function of short loops can use every site at once. To obtain a mass gap we still','need a positive rate uniform across the physical probes. A limit on individual loop','length cannot rule out collective measurements.'],555,10.8,16,ink)
link(36,819,'Reconstruction and entropy proof',base+'relative.md')
link(433,819,'Finite checks and examples',base+'check_relative.py')
c.showPage()

page(6,'What survives noise?','Each distinct short trace gets one independent Gaussian error of standard deviation σ.')
box(36,133,588,72,ink,8)
txt(52,154,'ONE LOCAL BIT    /    SU(2) WILSON TORUS',9,'B','#89DAD0')
row(52,175,['Three faces at a vertex give three color vectors. Ask whether their ordered frame','is right- or left-handed. This sign is unchanged by a gauge transformation.'],555,11,16,white)
cap(237,'01     HOW MUCH OF THE SLICE IS NEEDED?')
badge(620,237,'ESTABLISHED')
row(36,265,['The noise threshold for a block of radius r in lattice steps is (r / β) to power 1.5. The result holds','as β grows, from a fixed minimum radius up to a small positive power of β.'],588,11,17)
box(36,316,588,112,pale,8)
txt(52,342,'Below the threshold',12,'B',teal)
txt(349,342,'Above the threshold',12,'B',ink)
ln(327,331,327,411,line)
row(52,366,['Overlaps align neighboring frames.','Independent local votes can recover','the sign with vanishing error.'],262,10.8,16)
row(349,366,['Even an optimal decoder is left','with a fair guess as the noise to','threshold ratio diverges.'],260,10.8,16)
txt(36,452,'At a fixed positive ratio, success stays strictly between chance and certainty.',10,'R',sub,width=588)
cap(494,'02     WHERE THE ESTIMATOR BREAKS')
badge(620,494,'CONTROL')
row(36,518,['On one synthetic field of 512 sites, repeated noisy measurements can give one unstable','vote huge weight. In one run redundant paths cut 56 alignment errors to one, yet only','one of 96 pooled answers was correct. These trials use generated weak links.'],588,11,17)
cap(606,'03     WHAT FIXED POSITIVE NOISE ERASES')
badge(620,606,'ESTABLISHED')
row(36,631,['Even observing every site loses predictive power for any bounded gauge-invariant','target on a fixed lattice patch in the weak-coupling limit.'],588,11,17)
box(36,691,588,96,'#F4EAD5',7)
txt(52,715,'The physical question',12,'B',ochre)
badge(609,715,'OPEN')
row(52,741,['A fixed physical region contains more and more lattice sites as the mesh shrinks.','Does any signal from a physical probe survive noise on all the short traces?','To establish a mass gap we would still need a common positive decay rate.'],555,10.8,16,ink)
link(36,819,'Noise threshold and proof',base+'noise-loops.md')
link(442,819,'Noisy decoder experiment',base+'check_noise_loops.py')
c.showPage()

page(7,'Which readings need the field?','A noisy short trace can often be drawn from a distribution shared by all nearly flat inputs.')
box(36,133,588,72,ink,8)
txt(52,154,'THE ORDER MATTERS',9,'B','#89DAD0')
row(52,175,['First select the readings that still depend on the trace values. Then try to match','two possible fields on just those readings. Each group can use its own color frame.'],552,11,16,white)
cap(234,'01     SMALL GROUPS ON THE WILSON TORUS')
badge(620,234,'ESTABLISHED')
box(36,250,220,147,pale,8)
for j in range(6):
    for i in range(10):
        x,y=56+20*i,272+20*j
        if i<9:ln(x,y,x+20,y,line,.5)
        if j<5:ln(x,y,x,y+20,line,.5)
        circle(x,y,1.4,sub)
for i,j in [(0,1),(1,1),(1,2),(4,4),(6,0),(7,0),(8,3)]:
    x,y=56+20*i,272+20*j
    for dx,dy,ex,ey in [(0,0,20,0),(20,0,20,20),(20,20,0,20),(0,20,0,0)]:
        ln(x+dx,y+dy,x+ex,y+ey,teal,2.2)
txt(274,269,'The requested loops are sparse',13,'B',ink)
row(274,293,['At fixed positive noise, large connected groups','become unlikely. The Gaussian split reproduces the','exact measurement law. Detecting exceptional','loops still uses the field. The selection itself can','carry information.'],347,10.9,17)
txt(46,414,'Illustration of requested loops',9,'R',sub)
cap(459,'02     WHY A SINGLE FRAME CAN MISLEAD')
badge(620,459,'COMPARISON')
row(36,484,['For independent isotropic link errors around a flat background, a global twist disappears','from every group that does not wrap the torus. Matching the same random errors in a','single fixed frame can instead give a growing total mismatch.'],588,11,17)
cap(574,'03     A BIT SPREAD ACROSS THE GROUPS')
badge(620,574,'CONTROL')
row(36,598,['Choose distant signs whose product is the answer. Each small group is individually','uninformative. Repeating this pattern in many places allows even a noisy observer to','recover the answer. This constructed law has no Wilson dynamics.'],588,11,17)
box(36,684,588,105,'#F4EAD5',7)
txt(52,707,'The next question',12,'B',ochre)
badge(609,707,'OPEN')
row(52,732,['After reading the first groups, how much does a new group reveal about a distant','physical probe? A bound on the accumulated information, including the selection','labels, could settle visibility. The physical decay rate would still need proof.'],555,10.8,16,ink)
link(36,819,'Sparse representation and proof',base+'sparse.md')
link(429,819,'Frame and parity checks',base+'check_sparse.py')
c.showPage()

page(8,'Can earlier answers unlock a bit?','An observer may choose the next location using every previous answer. Start with no field data.')
box(36,133,588,76,ink,8)
txt(52,154,'A COMPARISON GAME',9,'B','#89DAD0')
row(52,176,['In one game every answer comes from the same lattice as the distant target.','In the other, each answer comes from a fresh lattice. Can the observer tell?'],555,11,16,white)
cap(241,'01     REPLACE THE FIRST ANSWER FIRST')
badge(620,241,'ESTABLISHED')
box(36,260,242,142,pale,8)
for j in range(4):
    y=285+30*j
    txt(48,y+3,'Step %d'%j,9,'B',sub)
    for i in range(4):
        x=114+41*i
        circle(x,y,10,teal if i<j else ink)
        txt(x,y+3,'F' if i<j else 'S',9,'B',white,'c')
txt(44,419,'F  Fresh sample       S  Shared lattice',9,'B',sub)
row(297,278,['At the switch, the location is chosen from','fresh answers. It is independent of the shared','lattice. The cost of that switch is bounded by','the dependence of one patch on its exterior.','An empty buffer must separate the patch','from all later queries and the target.'],324,10.9,17)
row(36,450,['This Wilson estimate charges only the number actually read. Its present range is small.'],588,11,16)
cap(493,'02     A LARGER RANGE WITH A LOCAL HYPOTHESIS')
badge(620,493,'CONDITIONAL')
row(36,517,['Reflection controls products of separated measurements, including products whose','order grows. Fresh noise makes successive changes cancel on average. The argument','requires a replication estimate for every smooth invariant test on a fixed patch.'],588,11,17)
box(36,582,588,73,pale,7)
txt(52,605,'For lattice side N and spacing of order N to the power b',11,'B',ink)
row(52,627,['With the proposed exponent three, a full packing loses the distant signal for','b > 1/3 with fixed Gaussian noise, or b > 1/2 for exact local link data.'],555,10.8,16)
box(36,685,588,105,'#F4EAD5',7)
txt(52,708,'Why this still leaves a wall',12,'B',ochre)
badge(609,708,'OPEN')
row(52,733,['The requests on page 7 can be much closer together. Their locations can also','depend on the actual field. A proof for the full experiment must control nearby','groups together and include the information revealed by selecting them.'],555,10.8,16,ink)
link(36,819,'Adaptive comparison and proof',base+'adaptive.md')
link(443,819,'Exact checks',base+'check_adaptive.py')
c.showPage()

page(9,'Count a neighborhood once','How much can a dense group of readings reveal about a distant target after earlier answers?')
box(36,133,588,78,ink,8)
txt(52,154,'THE JOINT COST',9,'B','#89DAD0')
row(52,177,['Enclose touching readings in one cube. Bound what all the links inside it can tell us','about the exterior, including any pattern a nonlinear decoder can extract.'],555,11,16,white)
cap(245,'01     RAW LINKS AND NOISY NEIGHBORS')
badge(620,245,'ESTABLISHED')
box(36,264,212,167,pale,8)
for w in (146,96,54):
    for j in (-1,1):
        ln(142-w/2,347+j*w/2,142+w/2,347+j*w/2,teal)
        ln(142+j*w/2,347-w/2,142+j*w/2,347+w/2,teal)
for j in range(3):
    for i in range(3):
        circle(126+i*16,331+j*16,4,ink)
for x,y in [(88,321),(174,408),(149,287),(106,364),(176,340),(135,383),(188,308)]:
    circle(x,y,3,ochre)
txt(273,281,'One SU(2) Wilson bound',13,'B',ink)
row(273,307,['The leading term is the eighth power of the','inner size divided by the buffer scale. It has','no multiplier counting the inner links.'],347,11,17)
row(273,377,['Earlier noisy readings in the buffer add a cost.','The comparison error still restricts the result','to small powers of the inverse coupling.'],347,11,17)
cap(480,'02     WHAT IF THE WHOLE SLICE IS OBSERVED?')
badge(620,480,'COMPARISON')
row(36,506,['Cross one shell at a time after conditioning on previous answers. In a Gaussian curl','model, color symmetry suppresses transmission at every step. Even all the noisy','readings together lose the distant field. The model is massless.'],588,11,17)
box(36,574,588,73,pale,7)
txt(52,596,'A test for a slice of side N',11,'B',ink)
row(52,617,['Three spatial dimensions give order N³ readings. It would suffice for the product of','shell contractions to fall faster than N to the power −1.5, with rare histories controlled.'],555,10.5,16)
box(36,680,588,106,'#F4EAD5',7)
txt(52,704,'The interacting case',12,'B',ochre)
badge(609,704,'OPEN')
row(52,729,['Very little shared information can coexist with a nearly perfect correlation of a','rare event. A Wilson argument must handle these tails or directly estimate how the','actual measured signal passes through each shell.'],555,10.8,16,ink)
link(36,819,'Block and shell arguments',base+'blocks.md')
link(422,819,'Finite checks',base+'check_blocks.py')
c.showPage()

page(10,'Can a slow signal keep its color?',
     'Following the links around two squares can demand two different directions for the same color.')
box(36,133,588,76,ink,8)
txt(52,155,'THE DIFFERENCE FROM THE MASSLESS CONTROL',9,'B','#89DAD0')
row(52,177,['A free wave can keep a fixed color frame. Any slow SU(2) Wilson response must twist,',
            'even one chosen after seeing all the links. Curvature can cover that cost.'],555,11,16,white)
cap(243,'01     A LOWER BOUND AND ITS LIMIT')
badge(620,243,'ESTABLISHED')
box(36,262,588,121,pale,8)
for dx,dy,color in [(-48,-23,teal),(48,-23,ochre)]:
    x,y=131,352
    path=[(x,y),(x+dx,y+dy),(x+dx,y+dy-42),(x,y-42),(x,y)]
    for (a,b),(d,e) in zip(path,path[1:]):
        ln(a,b,d,e,color,2)
    circle(x+dx,y+dy,3,color)
    ln(x,y,x+dx*1.5,y-4,color,1.4)
circle(131,352,4,ink)
row(238,286,['Two rotations with different axes force a minimum','mean squared twist of order 1 / β per unit of',
             'gradient energy. Concentrating on rare fields','costs derivatives. A local loop example shows',
             'why the sign of the action still matters.'],365,10.8,17,ink)
cap(423,'02     FREEZE THE EXTERIOR AND REDRAW THE INTERIOR')
badge(620,423,'CONDITIONAL')
row(36,450,['At one fixed physical side, a sufficiently large conditional gap in every box would',
            'rule out slow predictions under the reconstruction and approximation hypotheses.',
            'The weaker test tracks how much a particular prediction changes on resampling.'],588,11,17)
box(36,507,588,155,white,7)
txt(52,530,'Scaled conditional gap in a free scalar check',11,'B',ink)
txt(603,530,'64 lattice steps per side',9,'R',sub,'r')
for i,(label,value) in enumerate([('Massless',38.2656),('Mass × side = 10',138.2656)]):
    y=557+i*32
    txt(52,y+4,label,10,'R',ink)
    box(177,y-7,value*2.65,14,teal,2)
    txt(602,y+4,'%.2f'%value,10,'M',ink,'r')
mark=177+137.179757*2.65
ln(mark,540,mark,607,red,1.5)
txt(mark,621,'Sufficient Wilson threshold    137.18',9,'B',red,'r')
txt(52,645,'This number comes from the cost of overlapping boxes. It is dimensionless.',10,'R',sub)
box(36,688,588,98,'#F4EAD5',7)
txt(52,712,'The interacting test',12,'B',ochre)
badge(609,712,'OPEN')
row(52,737,['Hide the middle eighth. Can predictions from opposite ends keep their normalized',
            'overlap below 5 / 32? That would reduce the scaled response on enlargement.',
            'Page 11 removes the initial bound by changing the update rule.'],555,10.6,16,ink)
research='https://github.com/nihilist-narwhal/yang-mills/blob/codex/yang-mills-recon/'
link(36,819,'Twist and curvature',research+'twist.md')
link(253,819,'Box test',research+'boxes.md')
link(472,819,'Calibration',research+'check_boxes.py')
c.showPage()

page(11,'Redraw one box, then compare',
     'Replacing link derivatives with whole-box updates removes the need for a starting estimate.')
box(36,133,588,77,ink,8)
txt(52,155,'THE EXPERIMENT',9,'B','#89DAD0')
row(52,177,['Make two copies of an equilibrium field. Redraw one box in one copy. Evolve both',
            'independently. How much did that single change reduce their final agreement?'],555,11,16,white)
cap(244,'01     THE INITIAL COST IS NOW KNOWN')
badge(620,244,'ESTABLISHED')
box(36,265,588,123,pale,8)
for start in (58,160):
    for i in range(6):
        for j in range(6):
            shade=teal if (2*i+j)%5>1 else ink
            if start==160 and i in (2,3) and j in (2,3):
                shade=ochre
            box(start+i*11,286+j*11,9,9,shade,1)
txt(91,370,'Original',9,'B',ink,'c')
txt(193,370,'One redraw',9,'B',ink,'c')
row(252,287,['The change in the expected product equals a',
            'conditional variance. Integrated over update',
            'time, the cost for the initial box equals the',
            'variance left after one unit of evolution.',
            'This identity holds at every finite cutoff.'],356,10.8,17,ink)
cap(427,'02     THE EXTERIOR CAN SUPPLY A COLOR DIRECTION')
badge(620,427,'CONTROL')
row(36,454,['One color-neutral observable in a four-dimensional SU(2) box. The boundary touching',
            'the interior stays fixed. Only an exterior loop used by the observable changes.'],588,11,17)
box(36,497,588,153,white,7)
txt(52,520,'Overlap of predictions from opposite ends',11,'B',ink)
txt(603,520,'128 sites per direction',9,'R',sub,'r')
for j,(label,value) in enumerate([('Trivial loop',.096126),('Small rotation',.238736)]):
    y=547+j*32
    txt(52,y+4,label,10,'R',ink)
    box(177,y-7,value*1400,14,teal,2)
    txt(602,y+4,'%.3f'%value,10,'M',ink,'r')
mark=177+1400*5/32
ln(mark,530,mark,596,red,1.5)
txt(mark,610,'5 / 32',9,'B',red,'c')
txt(52,633,'Fixed box, weak-coupling limit. The physical experiment averages over exteriors.',10,'R',sub)
box(36,677,588,109,'#F4EAD5',7)
txt(52,701,'Can the shared direction survive at large scales?',12,'B',ochre)
badge(609,701,'OPEN')
row(52,726,['Under the fixed-pin assumptions, a zero gap forces a high overlap somewhere on',
            'a finite list of physical sizes. The proof allows that list to span a huge range.',
            'A test using two copies must also account for arbitrarily late updates.'],555,10.6,17,ink)
link(36,819,'Whole-box argument',research+'redraw.md')
link(253,819,'Exterior color',research+'anchor.md')
link(472,819,'Finite checks',research+'check_redraw.py')
c.showPage()

page(12,'Which disagreements matter?',
     'Three tests separate microscopic differences from the transmission of a slow physical signal.')
box(36,133,588,75,ink,8)
txt(52,155,'01     COUNTING ANY DISAGREEMENT',9,'B','#89DAD0')
row(52,177,['Two coupled redraws can still differ on many gauge-invariant readings near a face.',
            'The affected collar shrinks in physical units. A mismatch alone says little about mass.'],555,10.6,16,white)
cap(241,'02     CHANGE A DISTANT COLOR REFERENCE')
badge(620,241,'ESTABLISHED')
box(36,258,588,110,pale,8)
for j in range(4):
    for i in range(7):
        color=ochre if i==0 and j==1 else (teal if i in (4,6) and j in (0,2) else '#C7DCD9')
        box(55+i*19,278+j*19,15,15,color,2)
row(218,282,['For a slow signal, the effect of redrawing the gold',
            'box changes little when distant, separated boxes',
            'are redrawn. This limits thin color transports. A',
            'direction encoded across many regions may survive.'],385,10.7,17,ink)
cap(407,'03     ALTERNATE BETWEEN THE TWO ENDS')
badge(620,407,'COMPARISON')
row(36,433,['Draw the right end given the left, then the left given the right. Closing a cycle of',
            'these conditional draws suppresses weak channels in a bound on correlation.'],588,11,17)
box(36,479,588,167,white,7)
txt(52,501,'Three-color Gaussian test',11,'B',ink)
txt(602,501,'128 sites per direction  /  mass × side = 16',9,'R',sub,'r')
for j,(label,value) in enumerate([('Two rounds',.253513),('Four rounds',.143607),('Exact maximum',.106341)]):
    y=527+j*30
    txt(52,y+4,label,10,'R',ink)
    box(177,y-7,value*1410,14,teal if j<2 else sub,2)
    txt(602,y+4,'%.3f'%value,10,'M',ink,'r')
mark=177+1410*5/32
ln(mark,511,mark,606,red,1.5)
txt(mark,625,'5 / 32',9,'B',red,'c')
box(36,674,588,116,'#F4EAD5',7)
txt(52,699,'Can the cycle bound hold for physical Wilson boxes?',12,'B',ochre)
badge(609,699,'OPEN')
row(52,724,['Uniform control on a finite list of rectangles would avoid the infinite update-time',
            'integral. This asks for control even on rare exteriors. The alternative is to swap',
            'only the target predictions and estimate their weighted rejections, including at',
            'late times. Neither Wilson estimate has been established.'],555,10.6,16,ink)
link(36,819,'Disagreement',research+'disagreement.md')
link(227,819,'Color sensitivity',research+'scramble.md')
link(452,819,'Replica cycles',research+'replica.md')
c.showPage()

page(13,'Can a boundary carry a signal?',
     'An adversarial SU(2) exterior exposes a limit of the replica test and suggests a weaker condition.')
box(36,133,588,79,ink,8)
txt(52,155,'01     THE ATTACK',9,'B','#89DAD0')
row(52,177,['Cancel the forces that fix a color direction along a corner line. At weak coupling,',
            'the two ends agree almost perfectly when the box grows sufficiently slowly.'],555,11,16,white)
cap(247,'02     THE ADDED COLOR DIRECTION IS A RANDOM WALK')
badge(620,247,'ESTABLISHED')
box(36,265,588,142,pale,8)
txt(51,289,'First harmonic at β = 8',10,'B',ink)
for j,(steps,value) in enumerate([(2,.88018128),(32,.12976394),(128,.00028354)]):
    y=317+29*j
    txt(52,y+3,str(steps)+' steps',9,'R',ink)
    box(116,y-6,max(1,124*value),12,teal,1)
    txt(284,y+3,'%.5f'%value,9,'M',ink,'r')
row(303,290,['As the physical mesh shrinks, this color',
            'direction loses memory across the buffer.',
            'The calculation isolates one channel.',
            'Other correlations can still survive.',
            'The table gives the walk coefficient,',
            'not the full end correlation.'],310,10.5,17,ink)
cap(446,'03     REFRESH THE BOUNDARY BEFORE TESTING')
badge(620,446,'CONDITIONAL')
box(36,464,588,166,white,7)
box(63,481,130,130,pale,2)
box(82,500,92,92,ink,2)
txt(128,549,'Core',11,'B',white,'c')
for i in range(5):
    box(55+26*i,477,32,10,teal if i%2 else ochre,2)
    box(55+26*i,603,32,10,teal if i%2 else ochre,2)
    box(58,479+26*i,10,32,teal if i%2 else ochre,2)
    box(188,479+26*i,10,32,teal if i%2 else ochre,2)
row(226,491,['Leave a narrow collar around the core. Update',
            'overlapping patches of the outer boundary.',
            'The variance argument charges each update',
            'once, even when the order of updates matters.'],378,11,18,ink)
row(226,580,['A few local changes disrupt the tuned exterior.',
            'Ordinary rarity alone gives no such guarantee.'],378,10.6,17,sub)
box(36,662,588,122,'#F4EAD5',7)
txt(52,686,'The remaining test',12,'B',ochre)
badge(609,686,'OPEN')
row(52,711,['Can any starting exterior keep the expected end correlation high after the sweep?',
            'A bound strictly below 5 / 32 on the required physical boxes would suffice with',
            'the stated budget, reconstruction and approximation assumptions. The proof',
            'must still control collective boundary patterns that tolerate local changes.'],555,10.6,17,ink)
link(36,819,'Corner construction',research+'corner.md')
link(235,819,'Boundary sweep',research+'collar.md')
link(460,819,'Finite checks',research+'check_collar.py')
c.showPage()
page(14,'What survives a color rotation?',
     'Probabilistic gap route   /   Measure how well opposite ends of a box can predict each other.')
box(36,136,588,86,ink,8)
txt(52,159,'THE TEST AT FIXED LATTICE SIZE',10,'B','#89DAD0')
row(52,182,['A sparse boundary refresh disrupts a common color direction on the faces.',
            'A collective fluctuation can still transmit its size, even if we discard its direction.'],553,10.8,17,white)
cap(258,'01     THE OVERLAP TEST')
badge(618,258,'ESTABLISHED')
txt(52,290,'Successive limits with child fraction 9 / 16',11,'B',ink)
for j,(label,value,color) in enumerate([('One component',.565923,teal),('Squared length',.320269,teal),
                                        ('Required ceiling',.15625,ochre)]):
    y=320+34*j
    txt(52,y+3,label,10,'R',ink)
    box(170,y-8,620*value,14,color,2)
    txt(600,y+3,'%.5f'%value,10,'M',ink,'r')
row(52,425,['The teal bars are lower bounds. Take weak coupling first in each fixed lattice box,',
            'then increase the box size. In this order even changing the symmetric overlap',
            'cannot rescue the uniform test. The physical limit changes both scales together.'],550,10.6,17)
cap(503,'02     WHICH BOUNDARIES MATTER?')
badge(618,503,'CONDITIONAL')
box(36,521,588,141,white,8)
row(52,549,['At equilibrium, condition on an event with high average end correlation. How',
            'often does a sweep of the boundary patches take the field out of that event?',
            'Two 400-spin controls look equally bad from an all-positive start.'],555,10.8,17,ink)
txt(52,621,'Independent spins',10,'B',ink)
txt(52,644,'99.38% exit',13,'B',teal)
txt(326,621,'Tilted mean-field model',10,'B',ink)
txt(326,644,'3.54 × 10⁻¹⁷ exit probability',13,'B',ochre)
box(36,689,588,99,'#F4EAD5',7)
txt(52,713,'First test the ordinary Wilson mean',12,'B',ochre)
badge(609,713,'OPEN')
row(52,736,['If the mean misses the threshold at physical sizes, the whole space is a trap.',
            'If it passes, a sufficient exit bound for all high-correlation events would give',
            'the gap under the reconstruction and approximation assumptions.'],555,10.5,17,ink)
link(36,823,'Surface calculation',research+'surface.md')
link(234,823,'Exit criterion',research+'escape.md')
link(457,823,'Finite controls',research+'check_escape.py')
c.showPage()
page(15,'Can size lose its memory?',
     'A one-site SU(2) transfer calculation tests a way to weaken the scalar signal on page 14.')
box(36,136,588,88,ink,8)
txt(52,160,'THE COST OF STAYING ALIGNED',10,'B','#89DAD0')
row(52,184,['Two large, parallel color vectors pay zero magnetic energy. Small sideways',
            'fluctuations spoil the alignment. Preventing that motion costs kinetic energy.'],555,11,18,white)
cap(261,'01     CORRELATION OF A SQUARED LENGTH')
badge(618,261,'COMPARISON')
row(52,287,['Two spatial loops at one site, measured at two times. At β = 1024, after ten steps,',
            'the numerical transfer calculation gives the following correlations.'],550,10.6,16)
for j,(label,value,color) in enumerate([('Free',.961672,sub),('Interacting',.123162,teal)]):
    y=337+35*j
    txt(52,y+4,label,10,'B',ink)
    box(151,y-8,400*value,15,color,2)
    txt(600,y+4,'%.3f'%value,11,'M',ink,'r')
box(36,409,588,103,pale,7)
txt(52,434,'What the one-site proof covers',11,'B',teal)
row(52,459,['At weak coupling the memory time of size grows like the cube root of β with',
            'the interaction, compared with β for the free loop. The optimal rate applies',
            'to readings invariant under each center flip. Loop signs retain longer memory.'],555,10.6,17,ink)
cap(555,'02     INCREASE THE SPATIAL VOLUME')
badge(618,555,'OPEN')
row(52,581,['Force every spatial cell to move together. The decay rate then falls in inverse',
            'proportion to the side length L. This simple model cannot give a uniform gap.'],555,10.6,17)
box(36,626,588,145,white,7)
txt(52,653,'Free-energy cost of a half-turn, multiplied by L',11,'B',ink)
for x,label,val in [(52,'Constant mode','+6.283'),(245,'Other modes','−3.072'),(436,'Total','+3.211')]:
    txt(x,681,label,10,'R',sub)
    txt(x,708,val,16,'B',teal)
row(52,736,['Static Gaussian comparison at L = 128. Internal fluctuations reduce the cost.',
            'A proof still needs the time-dependent response of the interacting system.'],555,10.6,17)
link(36,823,'One-site proof',research+'valley.md')
link(228,823,'Spatial calculation',research+'holonomy.md')
link(460,823,'Transfer check',research+'check_valley.py')
c.showPage()
page(16,'How long does size remember?',
     'A physical slice reading can retain delayed responses after hidden variables are integrated out.')
box(36,136,588,88,ink,8)
txt(52,160,'A SIGN CHECK AT SEPARATED TIMES',10,'B','#89DAD0')
row(52,184,['From lag two onward the one-loop background gives positive action coefficients.',
            'The inverse covariance of a physical reading has nonpositive ones. Changing',
            'only the nearest-neighbor coupling cannot make these tails agree.'],550,10.5,16,white)
cap(260,'01     KEEP TRACK OF DELAYS')
badge(617,260,'ESTABLISHED')
row(52,286,['Turn the negative coefficients into positive weights. The spectral test counts',
            'every delay, giving long delays more weight. A small slow component can',
            'determine the decay rate even when it barely affects short measurements.'],548,10.7,17)
box(36,351,588,225,pale,8)
txt(52,377,'Size of one SU(2) loop in the two-loop model',12,'B',ink)
txt(52,397,'Numerical rate per time step at β = 1024. The first-lag estimate retains the static response.',10,'R',sub)
for i,(label,value,col) in enumerate([('First lag only',.214798,ochre),('Full transfer',.192383,teal)]):
    y=433+i*34
    txt(52,y+4,label,10,'B',ink)
    box(163,y-8,1570*value,15,col,2)
    txt(600,y+4,'%.4f'%value,11,'M',ink,'r')
txt(52,509,'The first-lag estimate is about 12% too high.',11,'B',ink)
row(52,532,['The reduced-model proof shows that some delays grow in proportion to the',
            'signal lifetime. No fixed number of time steps captures the full weighted sum.'],550,10.5,16)
cap(617,'02     THE PHYSICAL GAP TEST')
badge(617,617,'CONDITIONAL')
row(52,645,['After reconstruction, a common exponential rate passing the positive sum test',
            'on a total family gives a mass gap. The converse holds for every smaller rate.'],550,10.7,17)
box(36,698,588,83,'#F4EAD5',7)
txt(52,722,'What would move the proof forward?',11,'B',ochre)
badge(610,722,'OPEN')
row(52,745,['Bound the unmeasured tail in a spatially extended Wilson model, or keep enough',
            'of the hidden variables to estimate that tail uniformly as the volume grows.'],543,10.3,16,ink)
link(36,823,'Background sign',research+'response.md')
link(229,823,'Positive sum test',research+'memory.md')
link(453,823,'Delayed response',research+'delayed.md')
c.showPage()
page(17,'A hidden partner for the slow mode',
     'In the one-site SU(2) system, even a complete record of both sizes can miss an equally slow signal.')
box(36,136,588,90,ink,8)
txt(52,161,'FLIP ONE LOOP THROUGH THE WHOLE HISTORY',10,'B','#89DAD0')
row(52,185,['Every size and every squared commutator stays fixed. The signed relative',
            'reading flips. Both signs are equally likely given the full size record.'],550,11,18,white)
cap(262,'01     WHAT CAN THE TWO SIZES PREDICT?')
badge(617,262,'COMPARISON')
txt(52,293,'Fraction of mode variance recovered at β = 1024, two-loop transfer',11,'B',ink)
for i,(label,value,col) in enumerate([('Swap-odd mode',.9999996,teal),('Inversion-odd mode',0,ochre)]):
    y=331+i*39
    txt(52,y+4,label,10,'B',ink)
    box(195,y-8,306,15,pale,2)
    if value: box(195,y-8,306*value,15,col,2)
    txt(600,y+4,'> 99.999%' if value else '0%',11,'M',col,'r')
row(52,411,['The first fraction is numerical. The second is exactly zero by symmetry. One',
            'weighted relative trace captures about 99.63% of the hidden mode numerically.'],550,10.6,17)
cap(479,'02     WHY THEIR RATES COME TOGETHER')
badge(617,479,'ESTABLISHED')
box(36,497,588,125,pale,8)
row(52,526,['In the limiting oscillator, mix the two color vectors by a 45-degree change',
            'of basis. Their difference of squared lengths becomes twice their dot product.',
            'The dynamics are unchanged. The two readings have identical normalized',
            'correlations at every fixed rescaled time in this weak-coupling limit.'],550,10.9,19,ink)
box(36,665,588,109,'#F4EAD5',7)
txt(52,690,'Test a connection between distinct sites',11,'B',ochre)
badge(610,690,'OPEN')
row(52,716,['A spatial plaquette generally changes when one link is inverted. Determine',
            'whether the coupling between cells removes the signed signal or lets it travel.',
            'The one-site calculation alone cannot decide the physical mass gap.'],545,10.4,17,ink)
link(36,818,'Hidden partner',research+'partner.md')
link(230,818,'Transfer check',research+'check_retained.py')
link(454,818,'Spatial readings',research+'relative.md')
c.showPage()
page(18,'What can survive local errors?',
     'On a finite SU(2) spatial torus, the answer depends on which errors the signal must survive.')
box(36,136,588,89,ink,8)
txt(52,160,'A DESIGNED NOISE PROCESS',10,'B','#89DAD0')
row(52,184,['Rotate links in local color frames. Randomize phases using short loop readings.',
            'Hide the random choices. The circuit depth stays bounded as the lattice grows.'],555,11,18,white)
cap(265,'01     THREE FLUX BITS CAN REMAIN')
badge(617,265,'ESTABLISHED')
box(36,285,588,140,pale,8)
for j in range(8):
    x=54+(j%4)*54
    y=310+44*(j//4)
    box(x,y,45,33,white,4)
    txt(x+22.5,y+21,format(j,'03b'),11,'M',teal,'c')
txt(157,411,'Eight classical labels',10,'B',teal,'c')
row(288,310,['For a low transfer band the output can be',
             'made arbitrarily close to a measurement',
             'of global center flux followed by preparation',
             'of a fixed state for that flux. Even an',
             'entangled reference cannot restore a',
             'qubit hidden within one sector.'],324,10.4,17,ink)
cap(469,'02     A GAPLESS SIGNAL CAN HIDE LOCALLY')
badge(617,469,'COMPARISON')
for j in range(2):
    x=50+103*j
    box(x,502,90,90,pale,4)
    if j==0:
        for a in range(4):
            for b in range(4):
                circle(x+15+20*a,517+20*b,4.5,teal)
    else:
        circle(x+45,547,36,ochre)
    txt(x+45,612,['Separated','Connected'][j],9,'B',ink,'c')
row(268,509,['A soft photon pair can hide from a joint',
             'measurement on many separated detectors.',
             'One connected detector spanning its wavelength',
             'can read a signal. This happens in the vacuum',
             'sector of free Maxwell theory, without winding.'],349,10.6,18)
box(36,657,588,120,'#F4EAD5',7)
txt(52,682,'What does a long lifetime actually protect?',11,'B',ochre)
badge(610,682,'OPEN')
row(52,706,['A slow mode protects a bit under updates that preserve the joint law with',
            'an untouched neighbor in time. The designed errors fail this condition.',
            'Can an update meeting that condition still erase the bit at a fixed stride?'],550,10.5,18,ink)
link(36,818,'Center flux',research+'cleaning.md')
link(177,818,'Finite precision',research+'finite-code.md')
link(330,818,'Surviving bit',research+'surviving-bit.md')
link(451,818,'Maxwell control',research+'softcode.md')
c.showPage()
page(19,'Can independent slices share a neighbor?',
     'A stronger erasure test preserves each observed pair at equilibrium.')
box(36,135,588,175,pale,8)
for x,lab in [(124,'X'),(330,'Y'),(536,'X′')]:
    circle(x,202,24,teal)
    txt(x,208,lab,16,'B',white,'c')
for x in (148,354):
    ln(x,202,x+158,202,teal,1.4)
    txt(x+79,186,'Vacuum pair',10,'B',ink,'c')
ln(124,230,124,248,ochre,1.3)
ln(124,248,536,248,ochre,1.3)
ln(536,230,536,248,ochre,1.3)
txt(330,269,'Independent endpoints',11,'B',ochre,'c')
txt(330,291,'The observer gets only X′. Every input density then gives the same output law.',10,'R',ink,'c')
cap(350,'01     THE ELECTRIC CONSTRUCTION')
badge(617,350,'ESTABLISHED')
row(36,377,['For SU(2) with the magnetic action off, draw two independent links. Put a',
            'neighbor at equal distance from them on the unit three-sphere. A single',
            'density bound ensures the correct distribution of distances. This works',
            'link by link in any volume at a stride of about 0.324 β steps for large β.'],588,11,18)
cap(486,'02     WITH MAGNETIC INTERACTIONS')
badge(617,486,'ESTABLISHED')
for j,(heading,lines) in enumerate([
    ('One square',['At equal couplings β = 8, a finite',
                   'positive expansion and rational',
                   'error bounds certify one step for',
                   'continuous SU(2) variables.']),
    ('Two squares sharing a link',['At electric β = 1.6, an exact bound',
                   'covers all finite magnetic strengths',
                   'in the ferromagnetic range, including',
                   'the relative color orientation.'])]):
    x=36+300*j
    box(x,506,288,126,white,7)
    txt(x+14,530,heading,11,'B',ink)
    row(x+14,555,lines,261,10.4,17)
box(36,661,588,116,'#F4EAD5',7)
txt(52,686,'The remaining volume problem',11,'B',ochre)
badge(610,686,'OPEN')
row(52,710,['A common neighbor bounds the centered transfer norm by 1/√2. To use',
            'this for the physical gap we need a bounded physical stride as volume',
            'and β grow together, as well as a constructed continuum limit.'],550,10.5,18,ink)
link(36,818,'Erasure test',research+'coupling.md')
link(188,818,'Electric proof',research+'midpoint.md')
link(346,818,'Magnetic proof',research+'magnetic.md')
link(499,818,'Certificate',research+'check_lift.py')
c.showPage()
page(20,'One periodic box could suffice',
     'Sample two independent periodic systems. Keep both near slices and permute the two far slices.')
box(36,137,588,157,pale,8)
for x,title,flip in [(60,'True pairing',False),(362,'Exchanged pairing',True)]:
    txt(x+101,163,title,11,'B',ink,'c')
    for j in range(2):
        y=199+55*j
        y1=199+55*(1-j if flip else j)
        ln(x+39,y,x+163,y1,teal,1.8)
        circle(x+24,y,16,ink)
        circle(x+178,y1,16,teal)
        txt(x+24,y+4,['X','Z'][j],11,'B',white,'c')
        txt(x+178,y1+4,['Y','V'][j],11,'B',white,'c')
cap(330,'01     WHEN THE TWO LAWS ARE HARD TO TELL APART')
badge(619,330,'CONDITIONAL')
row(36,358,['Their Hellinger affinity B is exactly the purity of the normalized thermal transfer.',
            'Under the periodic transfer assumptions, B ≥ 0.981 on a single s × (2s)³ torus,',
            'even s ≥ 16, gives a lattice gap ≥ 1/s on all larger spatial rectangles.'],588,11,18)
box(36,431,588,71,ink,6)
txt(330,463,'B  =  Z(2s) / Z(s)²      •      pairing defect  =  1 − B',15,'S',white,'c')
txt(330,485,'Both partition functions use the same spatial box and coupling.',10,'R',white,'c')
cap(543,'02     WHEN A MEASUREMENT IS INCOMPLETE')
badge(619,543,'ESTABLISHED')
row(36,573,['A successful classifier can rule out a proposed box. A failed classifier may',
            'have missed the right measurement. E24 bounds this error using the weight τ',
            'lost when projecting the thermal amplitude onto the observed variables.'],588,11,18)
txt(330,661,'√(full defect)  ≤  √(observed defect)  +  2√(2τ)',15,'S',ink,'c')
box(36,693,588,85,'#F4EAD5',7)
badge(610,719,'OPEN')
txt(52,719,'The physical question',11,'B',ochre)
row(52,743,['Reach this threshold while the lattice spacing times s stays bounded,',
            'then control the continuum and infinite-volume limits.'],548,10.5,17,ink)
for x,t,url in [(36,'Strong coupling','E20-common-neighbor.md'),(195,'One-box test','E21-pairing.md'),
                (342,'Detector pilots','E22-E24-overview.md'),(493,'Tail bound','E24-detector-tail.md')]:
    link(x,818,t,research+url)
c.showPage()
page(21,'When winding loops keep a memory',
     'Four-dimensional SU(2) Wilson transfer at weak coupling. The order of limits matters.')
cap(153,'01     A FIXED PERIODIC BOX')
badge(619,153,'ESTABLISHED')
row(36,181,['One center-invariant winding reading D = 1 − (Tr H / 2)² approaches zero.',
            'Its logarithmic scale remains random and shared by both slices.'],588,11,18)
box(36,223,588,216,pale,7)
txt(64,249,'Limiting pairing defect',10,'B',ink)
for v in (0,.5,1):
    y=389-119*v
    ln(92,y,372,y,line)
    txt(80,y+4,'%g'%v,9,'R',sub,'r')
for j in range(100):
    y0=270+119*(1-j/100)**2
    y1=270+119*(1-(j+1)/100)**2
    ln(92+2.8*j,y0,92+2.8*(j+1),y1,teal,2.2)
for v in (0,.125,.25,.375,.5):
    txt(92+560*v,405,'%g'%v,9,'R',ink,'c')
txt(232,426,'Precision exponent a',10,'B',ink,'c')
circle(232,299.75,4,ochre)
txt(396,277,'At a = 0.25',11,'B',ochre)
txt(396,312,'0.75',24,'B',ink)
row(396,342,['Each far reading gets','independent Gaussian','noise with standard','deviation β to power −a.'],217,10.2,16)
cap(476,'02     GROWING SPATIAL CUBES WITH β ≥ A L¹⁶')
badge(619,476,'ESTABLISHED')
row(36,506,['The top states in all eight electric flux sectors lie exponentially close together.',
            'Keeping only zero flux leaves many low states. For side L, their energy above',
            'the ground is at most a constant times L³ / β to power 1/4 in lattice units.'],588,11,18)
box(36,582,588,66,ink,6)
txt(330,609,'Even neutral purity tends to zero for time of order L.',13,'B',white,'c')
txt(330,631,'The periodic test requires purity near one.',10,'R',white,'c')
cap(689,'03     WHERE THE PROOF STOPS')
badge(619,689,'OPEN')
row(36,718,['The comparison pays an error on every link to detect a cost of order 1/L.',
            'At larger physical volumes this loses control. The estimate is an upper bound',
            'on small-box energies and leaves the continuum mass gap open.'],588,11,18)
for x,t,url in [(36,'Noise law','E25-periodic.md'),(184,'Winding barrier','E26-barrier.md'),
                (344,'State count','E27-count.md'),(488,'Neutral trial states','E28-neutral.md')]:
    link(x,818,t,research+url)
c.showPage()
page(22,'Averaging over the starting slice',
     'Independent curvature work and its connection to a transfer test with no count of modes.')
cap(153,'01     WHAT GAUGE INVARIANCE BUYS')
badge(619,153,'ESTABLISHED')
row(36,181,['On a simple lattice the gauge constraint forces a nonzero Hessian cost.',
            'For four-dimensional SU(2) the curvature lower bound rises from 1/2 to 3/4.',
            'The improved E35 calculation gives a lattice gap for 0 < β < 3/16.'],588,11,18)
box(36,245,588,163,pale,7)
txt(54,271,'TWO CONDITIONAL REDRAWS',10,'B',teal)
for j in range(4):
    ln(112+108*j,323,181+108*j,323,teal,1.5)
for j,label in enumerate(['Y','X₁','Y₁','X₂','Y₂']):
    x=92+108*j
    circle(x,323,20,ink if j%2==0 else teal)
    txt(x,327,label,11,'B',white,'c')
row(54,371,['Hold the starting slice A. Draw each X from the bridge between A and the',
            'current Y, then draw a new endpoint from X. Finally average over A.'],550,10.5,17,ink)
cap(446,'02     HOW MUCH OF THE ENDPOINT SURVIVES?')
badge(619,446,'CONDITIONAL')
row(36,474,['Compare the covariance between readings of Y and Y₂ with the original',
            'conditional variance. A ratio below 1/4 by a fixed margin for every reading',
            'would suffice at a bounded physical stride, uniformly over the required boxes.'],588,11,18)
box(36,553,588,108,ink,7)
txt(54,579,'SIX INTERACTING BINARY PLAQUETTES    /    SLOW CONTROL',9,'B','#89DAD0')
for x,value,lab in [(54,'0.01889','Lower estimate from the test'),(346,'0.01895','Direct transfer gap')]:
    txt(x,619,value,22,'S',white)
    txt(x,641,lab,10,'R',white)
cap(704,'03     OPEN AT THE PHYSICAL SCALE')
badge(619,704,'OPEN')
row(36,733,['Independent copies leave the worst ratio unchanged. The interacting estimate',
            'needs control of the midpoint error in E33, including the vacuum average.',
            'The small binary experiment is a numerical check only.'],588,11,18)
for x,t,url in [(36,'Independent review','E29-E32-review.md'),(201,'Physical gap','E30-transfer.md'),
                (349,'Averaged test','E32-average.md'),(491,'Midpoint error','E33-midpoint.md')]:
    link(x,818,t,research+url)
c.showPage()
page(23,'How far does curvature take us?',
     'The independent branch posed a sharp plaquette inequality and a test of vacuum curvature.')
cap(152,'01     THE FOURTH CORNER')
badge(619,152,'ESTABLISHED')
box(36,172,588,162,pale,7)
for x,y,x1,y1 in [(81,210,177,210),(177,210,177,296),(177,296,81,296),(81,296,81,210)]:
    ln(x,y,x1,y1,teal,2)
for j,(x,y) in enumerate([(81,210),(177,210),(177,296),(81,296)]):
    circle(x,y,13,teal if j<3 else ochre)
    txt(x,y+4,str(j+1),11,'B',white,'c')
txt(237,207,'One rotation links the four corners.',12,'B',ink)
row(237,232,['Carry the color rotation all the way around the square.',
            'A four-mode Fourier transform gives the sharp Hessian',
            'bound. In four dimensions this yields a transfer gap',
            'for SU(2) up to β < 3/16 at fixed lattice spacing.'],366,10.8,19)
cap(376,'02     WHERE THE POINTWISE PROOF FAILS')
badge(619,376,'ESTABLISHED')
row(36,405,['On sufficiently large even SU(2) cubes at β > 0.52, a single regular orbit',
            'has negative conditional curvature for every time stride. This obstruction',
            'still leaves open the possibility of a positive variance bound on average.'],588,11,18)
box(36,492,588,122,ink,7)
txt(54,517,'THE AVERAGED TEST    /    GAUSSIAN SINGLET CONTROL',9,'B','#89DAD0')
txt(57,574,'7/8',33,'S',white)
row(170,546,['Minimum fraction of the true gap recovered by the test.',
            'This bound is sharp as the free cube grows at fixed stride.',
            'In this ordered limit the gap itself tends to zero.'],435,10.6,19,white)
cap(659,'03     THE REMAINING QUESTION')
badge(619,659,'OPEN')
row(36,691,['The Gaussian calculation sends β to infinity before increasing the side.',
            'At fixed physical size the lattice grows together with β. The outstanding',
            'estimate must keep track of interactions in that joint limit.'],588,11,19)
for x,t,url in [(36,'Plaquette proof','E34-sharp.md'),(189,'Transfer bound','E35-transfer.md'),
                (344,'Vacuum obstruction','E36-vacuum.md'),(509,'Gaussian test','E37-seven-eighths.md')]:
    link(x,818,t,research+url)
c.showPage()
page(24,'What do extra redraws recover?',
     'A second cancellation removes the leading error for short diffusive steps.')
cap(152,'01     THE NEW TEST')
badge(619,152,'ESTABLISHED')
row(36,184,['Combine the second, third and fourth conditional covariances for the same',
            'reading. The resulting test recovers the full leading gap in the Gaussian',
            'cube and as the step shrinks on each fixed smooth compact diffusion.',
            'The first limit has vanishing mass. The second keeps the system fixed.'],588,11,19)
cap(301,'02     DOUBLE WELL ON A CIRCLE')
badge(619,301,'CONTROL')
box(36,323,588,203,pale,7)
txt(55,348,'Fraction of the grid gap recovered     /     480 points, step 0.000625',10.8,'B',ink)
for j,(label,value) in enumerate([('Two redraws',0),('Four redraws',.07475499/.08199088),
                                  ('Five redraws',.07781078/.08199088)]):
    y=380+j*35
    txt(55,y,label,10.7,'R',ink)
    box(177,y-12,350,14,'#CCDAD9',3)
    if value: box(177,y-12,350*value,14,teal,3)
    txt(602,y,f'{100*value:.1f}%',11,'B',ink,'r')
txt(55,498,'The smooth double well defeats the two-redraw test at every small enough step.',10,'R',sub)
cap(572,'03     WHERE A FIXED NUMBER CAN FAIL')
badge(619,572,'ESTABLISHED')
row(36,604,['On three states, a rare middle state leaves some endpoint variance almost',
            'unpredictable. For increasing polynomial tests that omit the first power,',
            'the required degree grows without bound as transitions become rarer.'],588,11,19)
cap(705,'04     PHYSICAL SCALE')
badge(619,705,'OPEN')
row(36,736,['Can the error be bounded uniformly while the lattice grows and interactions',
            'persist? The finite-system calculation gives no such uniform estimate.'],588,11,19)
for x,t,url in [(36,'Four redraws','E38-redraw.md'),(183,'Diffusion theorem','E39-diffusion.md'),
                (354,'Bottleneck','E40-bottleneck.md'),(505,'Grid checks','check_four_redraws.py')]:
    link(x,818,t,research+url)
c.showPage()
page(25,'Which clock sees the barrier?',
     'A rotor can change its physical state much faster than a local sampler can change winding.')
cap(152,'01     THE SAME PATH, TWO READINGS')
badge(619,152,'ESTABLISHED')
box(36,175,588,160,pale,7)
for i,(title,desc,col) in enumerate([('Winding','Changes sign under reversal',ochre),
                                    ('E30 pair reading','Unchanged under reversal',teal)]):
    x=60+i*288
    txt(x,205,title,12,'B',ink)
    txt(x,228,desc,10,'R',sub)
    for j in range(3):
        circle(x+31+j*72,268,5,col)
    ln(x+36,268,x+98,268,col,1.4)
    ln(x+108,268,x+170,268,col,1.4)
    txt(x+103,303,'Derivatives subtract' if i==0 else 'Conditional means add',11,'B',col,'c')
cap(379,'02     QUANTUM ROTOR AT LARGE COUPLING')
badge(619,379,'CONTROL')
row(36,410,['For the time sums in E30 each adjacent pair is read symmetrically. This',
            'restriction recovers the leading physical mass even though winding forces',
            'the full Euclidean gradient constant to be exponentially small.'],588,11,19)
box(36,490,588,114,ink,7)
txt(54,516,'ROTOR AT β = 16     /     MASS IN LATTICE UNITS',9,'B','#89DAD0')
for x,value,lab in [(54,'0.03077','Lower bound from one symmetric pair'),(360,'0.03229','Exact transfer mass')]:
    txt(x,560,value,22,'S',white)
    txt(x,582,lab,10,'R',white)
cap(659,'03     WILSON THEORY')
badge(619,659,'OPEN')
row(36,691,['The same symmetry holds for the gauge model. The rotor proof also uses',
            'continuous rotations acting on the physical modes. An estimate for every',
            'symmetric gauge-invariant pair still needs a replacement for that step.'],588,11,19)
for x,t,url in [(36,'Space-time test','E30-transfer.md'),(191,'Group constants','E35-transfer.md'),
                (352,'Rotor proof','E41-rotor.md'),(503,'Numerical checks','check_rotor_even.py')]:
    link(x,818,t,research+url)
c.showPage()
page(26,'A false signal in a pair of slices',
     'A rare relative link can look persistent to a gradient test even as the time step shrinks.')
cap(153,'01     A SECOND PEAK')
badge(619,153,'ESTABLISHED')
box(36,173,588,176,pale,7)
import math
def potential_point(i):
    x=2*math.pi*i/160
    return 57+1.46*i,263-52*(math.cos(x)+math.cos(2*x))/2
for i in range(160):
    ln(*potential_point(i),*potential_point(i+1),teal,1.6)
circle(*potential_point(80),4,ochre)
txt(174,248,'Rare peak',9,'B',ochre,'c')
txt(57,199,'Identity',9,'B',teal)
txt(174,328,'Relative angle on the circle',9,'R',sub,'c')
row(319,201,['A reading can isolate the rare peak',
            'with very little gradient energy.',
            'This circle example illustrates a',
            'barrier that also occurs at center',
            'elements of SU(N) for N ≥ 5 with',
            'the defining Wilson kernel.'],290,10.6,21)
cap(391,'02     HOLD THE FIRST SLICE FIXED')
badge(619,391,'ESTABLISHED')
row(36,420,['Draw a new second slice. Charge the conditional variance of the reading',
            'alongside the original gradient cost. The rare relative peak loses its signal,',
            'while a slow physical reading changes little.'],588,11,19)
box(36,502,588,112,ink,7)
txt(54,528,'CIRCLE WITH TWO HARMONICS    /    PAIR CONSTANTS AT β = 64',9,'B','#89DAD0')
for x,value,lab in [(54,'1.96 × 10⁻¹⁴','Original trial upper estimate'),(342,'0.5','Proved lower bound after redraw')]:
    txt(x,570,value,21,'S',white)
    txt(x,594,lab,10,'R',white)
cap(660,'03     WHAT REFINING TIME PROVES')
badge(619,660,'OPEN')
row(36,691,['With the spatial graph and potential fixed, the repaired bound recovers',
            'the leading Hamiltonian gap. Controlling it as the spatial lattice grows',
            'requires new estimates on the interacting vacuum.'],588,11,19)
for x,t,url in [(36,'Pair test','E41-rotor.md'),(158,'Barrier proof','E42-barriers.md'),
                (321,'Redraw repair','E43-refresh.md'),(491,'Numerical checks','check_pair_barrier.py')]:
    link(x,818,t,research+url)
c.showPage()
page(27,'Where can a slow state hide?',
     'A bound on high magnetic action holds for every superposition in a fixed low-energy band.')
cap(151,'01     WHY THE POINTWISE SIGN FAILS')
badge(619,151,'ESTABLISHED')
row(36,183,['In uniform SU(2) flux, symmetry forces the vacuum gradient to vanish.',
            'A cube still has a nonzero boundary force. Averaging over the exterior',
            'instead gives a drift bound for the Hamiltonian block marginal.'],588,11,19)
cap(285,'02     DIRECTLY ON THE WILSON LATTICE')
badge(619,285,'ESTABLISHED')
box(36,305,588,204,pale,7)
patch={(2,1),(2,2),(3,2),(3,3),(4,3),(3,4),(5,3)}
for xx in range(8):
    for yy in range(6):
        box(55+23*xx,326+23*yy,20,20,ochre if (xx,yy) in patch else '#BBD3D1',2)
circle(134,405,4,white)
txt(145,484,'Schematic slice through cubes',9,'R',sub,'c')
row(267,338,['Mark cubes whose average plaquette action',
            'exceeds the threshold. The chance that a',
            'fixed root belongs to a connected set of',
            'marked cubes decays exponentially in set',
            'size under the conditions of E46. The proof',
            'requires no independence between cubes.'],342,10.9,21)
box(36,538,588,86,ink,7)
txt(54,563,'ONE SUFFICIENT REGIME    /    LARGE β',9,'B','#89DAD0')
txt(54,599,'Cube side ⌈4β⌉',16,'S',white)
txt(325,599,'Action threshold 4/β',16,'S',white)
cap(674,'03     THE LOW-ACTION REGION')
badge(619,674,'OPEN')
row(36,704,['Many distinct states can avoid these clusters. The next problem is to',
            'control slow motion within the remaining region, including thin flux',
            'structures and fields that vary slowly across many cubes.'],588,11,19)
for x,t,url in [(36,'Flux example','E44-flux.md'),(180,'Block marginal','E45-block.md'),
                (334,'Wilson bound','E46-wilson-block.md'),(490,'Numerical checks','check_block_drift.py')]:
    link(x,818,t,research+url)
c.showPage()
page(28,'When doubling changes sign',
     'Comparison model   /   Two orthogonal half-turns on a square torus in two-dimensional O(3)')
cap(151,'01     TWO RIGOROUS LIMITS')
badge(619,151,'ESTABLISHED')
for x,title,formula,reason in [
    (36,'0 < β ≤ ½    /    every L ≥ 2','1 − r(2L) < ½ (1 − r(L))','Winding loops in a periodic ensemble'),
    (336,'β → ∞    /    each fixed L ≥ 2','r(2L) / r(L) → 0','The minimum twist energy increases')]:
    box(x,171,288,112,pale,7)
    txt(x+15,197,title,10,'B',teal)
    txt(x+15,233,formula,17,'S',ink,width=259)
    txt(x+15,264,reason,10,'R',sub,width=259)
cap(325,'02     FIRST DOUBLING    /    CONTINUOUS-SPIN SIMULATION')
badge(619,325,'CONTROL')
box(36,345,588,263,white,7)
txt(55,370,'Log of the 4 × 4 ratio divided by the 2 × 2 ratio',11,'B',ink)
txt(55,390,'Positive values mean the twist costs less on the larger square.',10,'R',sub)
for tick in [-.4,0,.3,.6]:
    y=501-146*tick
    ln(96,y,594,y,ink if not tick else line,.95 if not tick else .45)
    txt(81,y+3,'%g'%tick,9,'M',sub,'r')
for b,v in [(.5,.21213),(.8,.46868),(1,.59544),(1.5,.38724),(1.7,.12142),(1.8,-.03454),(2,-.36416)]:
    x=110+(b-.5)*310
    y=501-146*v
    col=teal if v>0 else red
    ln(x,501,x,y,col,2)
    circle(x,y,4,col)
    txt(x,582,'%g'%b,9,'M',ink,'c')
txt(605,582,'β',10,'B',sub)
txt(37,631,'The crossing estimate applies only to this pair of sizes. See E48 for sampling errors.',10,'R',sub,width=587)
cap(687,'03     WHICH SCALES CAN STILL WORK?')
badge(619,687,'OPEN')
row(36,720,['Two replicas cancel the bulk factors before taking bounds. The next test',
            'is to remove the classical energy shift, then compare larger squares at',
            'matched twist ratios. The results here give no Yang–Mills gap estimate.'],588,11,19)
for x,t,url in [(36,'Gluing proof','E47-klein.md'),(174,'Loop proof','E48-loops.md'),
                (315,'Exact arithmetic','check_klein_exact.py'),(484,'Gluing test','check_klein_gluing.py')]:
    link(x,818,t,research+url)
c.showPage()
page(29,'Where the stiffness is lost',
     'Planar O(3)   /   First double the width, then double the direction carrying the twist.')
cap(151,'01     LOSS ON EACH DOUBLING')
badge(619,151,'ESTABLISHED')
box(36,172,588,96,ink,7)
txt(54,199,'AT EACH FIXED L, AS β → ∞',9,'B','#89DAD0')
txt(54,242,'Y(L) − Y(2L)   →   a value above 1/15',18,'S',white)
row(36,297,['Taking L large afterwards gives 0.07355. For the planar XY model',
            'the same limit is zero, even though its corrected twist gain can be positive.'],588,11,18)
cap(358,'02     SPLITTING THE LOSS    /    8 × 8 TO 16 × 16')
badge(619,358,'CONTROL')
box(36,377,588,219,white,7)
for x,t in [(56,'β'),(139,'Widen'),(295,'Lengthen'),(551,'Net loss')]:
    txt(x,404,t,10,'B',ink)
for i,(b,a,v) in enumerate([('1.0',.003169,.023318),('1.5',.013530,.135923),
                             ('2.0',.002110,.093975),('5.0',-.003138,.085195),('30.0',-.002750,.081937)]):
    y=432+32*i
    txt(57,y,b,10,'M',sub)
    txt(136,y,'%+.4f'%a,10,'M',teal if a>=0 else red)
    txt(295,y,'%.4f'%v,10,'M',sub)
    box(360,y-9,1210*v,9,teal,2)
    txt(550,y,'%.4f'%(a+v),10,'M',ink)
txt(37,618,'Monte Carlo estimates. Negative widening loss means stiffness increased. E50 reports errors.',10,'R',sub,width=587)
cap(664,'03     TWO ESTIMATES STILL NEEDED')
badge(619,664,'OPEN')
row(36,694,['Bound the loss as the box grows with β. Then control the raw deficit',
            'or stiffness through the infrared. Exponential decay of either yields',
            'a spin bound under the corresponding boundary conditions. The',
            'correction alone leaves an algebraic tail even in a disordered system.'],588,11,19)
for x,t,url in [(36,'XY and 3D tests','E49-countermodels.md'),(190,'Replica split','E50-helicity.md'),
                (332,'Spin bound','E51-spin.md'),(484,'Rational checks','check_helicity.py')]:
    link(x,818,t,research+url)
c.showPage()
page(30,'A comparison for discrete spins',
     'The rotor sets a lower bound if the two thermal profiles admit a common comparison.')
cap(151,'01     MATCH THE INITIAL MEAN')
badge(619,151,'ESTABLISHED')
row(36,183,['For increasing concave energy as a function of spin Casimir, the loss',
            'is at least that of a linear rotor with the same initial stiffness. The rotor',
            'loses more than 1/9 in Y(H) − 2Y(2H) when Y(H) is at least 0.15.'],588,11,19)
cap(270,'02     A CANDIDATE THROUGH SPIN FOUR')
badge(619,270,'CONTROL')
box(36,291,588,287,white,7)
txt(55,318,'Width 4   /   Time 2 → 4   /   β = 1',11,'B',ink)
txt(55,339,'The comparison slope can stay flat while the initial slope rises.',10,'R',sub)
for v in (.3,.4,.5,.6):
    y=524-475*(v-.26)
    txt(85,y+3,'%.1f'%v,9,'M',sub,'r')
    ln(99,y,583,y,line,.5)
for i,(u,v,s) in enumerate([(.36380,.58088,.38926),(.38926,.42287,.38926),
                              (.33875,.34815,.33875),(.29842,.30241,.29842)]):
    x=155+i*124
    def py(z):return 524-475*(z-.26)
    ln(x,py(u),x,py(v),sub,1.4)
    circle(x,py(u),3,ink)
    circle(x,py(v),3,ink)
    ln(x-27,py(s),x+27,py(s),teal,3)
    txt(x,539,'%d → %d'%(i,i+1),9,'M',sub,'c')
txt(55,564,'Vertical range from the two measured slopes',9,'R',sub)
ln(344,561,370,561,teal,3)
txt(381,564,'Decreasing comparison slope',9,'B',teal)
cap(624,'03     THE HIGHER SPINS')
badge(619,624,'OPEN')
row(36,657,['Purity can increase with spin on an 8 × 4 strip at high temperature.',
            'The next test weights each slope violation by its contribution to the',
            'mean. A proof must control all spins and the width change together.'],588,11,20)
for x,t,url in [(36,'Comparison proof','E52-rotor.md'),(202,'Strip tests','E53-strips.md'),
                (340,'Rotor certificate','check_rotor.py'),(490,'Spectrum code','check_strip.py')]:
    link(x,818,t,research+url)
c.showPage()
page(31,'What survives widening?',
     'For the first nonzero change in stiffness, the contributing circuit must wind in both directions.')
cap(149,'01     TWO KINDS OF WINDING')
badge(619,149,'ESTABLISHED')
for i,pts in enumerate([[(0,0),(1,0),(1,2),(0,2),(0,4)],
                        [(0,0),(1,0),(1,1),(2,1),(2,2),(3,2),(3,3),(4,3),(4,4)]]):
    x=36+300*i
    box(x,169,288,215,white,6)
    for j in range(5):
        ln(x+88+j*28,193,x+88+j*28,305,line,.6)
        ln(x+88,193+j*28,x+200,193+j*28,line,.6)
    for (u,v),(r,s) in zip(pts,pts[1:]):
        ln(x+88+28*u,305-28*v,x+88+28*r,305-28*s,teal,3)
    for u,v in pts: circle(x+88+28*u,305-28*v,3.5,teal)
    txt(x+144,337,['Row response','Stiffness response'][i],11,'B',ink,'c')
    txt(x+144,360,['Horizontal steps cancel','Both directions wind once'][i],10,'R',sub,'c')
row(36,411,['On a lifted 4 × 4 torus, the left circuit contributes to individual rows at',
            'order six. The right circuit contributes to the width gain at order eight.'],588,11,18)
cap(477,'02     CHARGE MEASUREMENTS AT WIDTH 16')
badge(619,477,'CONTROL')
box(36,494,588,160,pale,7)
for x,s in [(55,'β'),(143,'Parallel loss'),(300,'Comparison estimate'),(500,'Cold tail bound')]:
    txt(x,519,s,10,'B',ink)
for j,(b,v,s,t) in enumerate([('1.5','0.1379','0.0555','0.000076'),('2.0','0.0937','0.0524','0.000003'),
                             ('3.0','0.0907','0.0509','0.000006'),('4.0','0.0823','0.0475','0.000004')]):
    for x,k in [(55,b),(143,v),(300,s),(500,t)]:
        txt(x,547+27*j,k,10,'M',sub)
txt(37,676,'Rounded values. The comparison uses sampled inputs. See E55 for uncertainties and methods.',10,'R',sub,width=587)
cap(719,'03     THE CROSSOVER')
badge(619,719,'OPEN')
row(36,750,['The tail is small in these tests. The remaining work is to bound the',
            'low-spin penalty and widening at the same coupling as the box grows.'],588,11,18)
for x,t,url in [(36,'Winding proof','E54-winding.md'),(178,'Charge estimator','E55-columns.md'),
                (345,'Loop checks','check_winding.py'),(491,'Sample analysis','check_columns.py')]:
    link(x,818,t,research+url)
c.showPage()
page(32,'What parity matching removes','Planar O(3)     /     E56–E58     /     The width gain splits into a parity term and a residual.')
cap(152,'01     A CONNECTED COUNTEREXAMPLE')
badge(619,152,'ESTABLISHED')
box(36,172,588,252,pale,7)
def graphxy(i,j):
    return 67+34*i,211+34*j
for i in range(6):
    for j in range(6):
        circle(*graphxy(i,j),1.8,line)
for points,color in [
    ([(1,1),(1,-.5)],ochre), ([(1,5.5),(1,4),(4,4),(4,2),(3,2)],ochre),
    ([(1,1),(0,1),(0,-.5)],ochre), ([(0,5.5),(0,3),(3,3),(3,2)],ochre),
    ([(2,1),(1,1),(1,2),(3,2),(3,1),(2,1)],teal),
    ([(-.5,5),(5.5,5)],teal)]:
    for a,b in zip(points,points[1:]):
        ln(*graphxy(*a),*graphxy(*b),color,2.5)
for i in [-.065,.065]:
    ln(*graphxy(2+i,1),*graphxy(2+i,2),teal,2.3)
for i,j in [(1,1),(3,2),(2,2),(2,1),(0,5),(1,5)]:
    circle(*graphxy(i,j),3.8,ink)
txt(286,208,'Weight ratio   695 / 681 > 1',16,'B',ink)
row(286,238,['The two neutral paths cross the vertical',
             'seam. The bottom ring winds once in x.',
             'Each path continues at the opposite edge.'],320,11,17)
for y,t,col in [(305,'Charged paths',teal),(327,'Neutral paths',ochre)]:
    ln(287,y-4,311,y-4,col,2.5)
    txt(321,y,t,10,'B',col)
row(286,358,['Repeating the pattern m times along one',
             'ring gives (695 / 681)ᵐ. The covariance',
             'identity still holds.'],320,11,17)
cap(466,'02     FIRST NONZERO POWER OF THE COUPLING')
badge(619,466,'ESTABLISHED')
for y,t,n in [(498,'Full width gain',2),(543,'After matching',3)]:
    txt(36,y+16,t,11,'B',ink)
    box(175,y,129*n,24,teal if n==2 else ink,4)
    txt(175+129*n+15,y+16,str(n)+'L',11,'B',ink)
row(36,606,['Every surviving term crosses each horizontal cut at least once. After parity',
            'matching it also crosses every vertical cut at least twice. Both leading',
            'coefficients are negative. The residual changes sign at fixed size.'],588,11,18)
cap(702,'03     THE MISSING ESTIMATE')
badge(619,702,'OPEN')
row(36,736,['Bound the positive part of the residual through the crossover while controlling',
            'the parity term. Ordering charges one by one fails even where the total sign',
            'is known. Keep the weighted sum intact.'],588,11,18)
for x,t,url in [(36,'Switching proof','E56-switch.md'),(190,'Parity split','E57-parity.md'),
                (318,'Residual series','E58-residual.md'),(490,'Exact checker','check_switch.py')]:
    link(x,818,t,research+url)
c.showPage()
page(33,'One shared spin direction','Planar O(3)     /     E59     /     Bound the width gain directly by comparing smoothed charge tails.')
cap(155,'01     PRESERVE THE SECOND MOMENT')
badge(619,155,'ESTABLISHED')
for x,title,eq,desc in [(36,'Independent squares','M + M′','Two independent spin directions'),
                       (339,'Rescaled square','√2 M','One direction, as in the wide box')]:
    box(x,180,285,114,pale,6)
    txt(x+16,205,title,11,'B',ink)
    txt(x+16,245,eq,21,'S',teal)
    txt(x+16,275,desc,10,'R',sub,width=259)
row(36,326,['Both references have the same variance. Add equal Gaussian noise to the scaled',
            'charges and integrate only the positive excess of the wide box’s right tail.',
            'At fixed size the independent comparison costs order β. The rescaled one',
            'has a limiting cost below .054, with no assumption on the parity sign.'],588,11,18)
cap(428,'02     HOW MUCH OF THE 1/18 BUDGET DOES THIS USE?')
badge(619,428,'CONTROL')
txt(36,461,'Width',10,'B',ink)
txt(125,461,'Cold limit by quadrature',10,'B',teal)
txt(362,461,'Sample at β = 2',10,'B',ochre)
for i,(L,cold,mc) in enumerate([(2,.03033,.02458),(4,.01971,.01593),(8,.01730,.01186),(16,.01675,.01463)]):
    y=480+i*39
    txt(42,y+15,str(L),11,'M',ink)
    for j,(v,col) in enumerate([(cold,teal),(mc,ochre)]):
        box(125,y+j*12,456*18*v,9,col,2)
        txt(133+456*18*v,y+8+j*12,'%.4f'%v,9,'M',col)
ln(581,475,581,632,red,1.3)
txt(581,461,'1/18',10,'B',red,'c')
txt(36,657,'The samples are estimates. At width 16 the longer run gave 0.0146 ± 0.0017.',10,'R',sub)
cap(705,'03     ORDER OF LIMITS')
badge(619,705,'OPEN')
row(36,740,['The bound holds as β tends to infinity with width fixed. A proof needs control',
            'as width and β grow together, plus a larger parallel loss at those same scales.'],588,11,18)
for x,t,url in [(36,'Comparison proof','E59-aligned.md'),(208,'Tail tests','check_aligned.py'),
                (333,'Charge estimator','E55-columns.md'),(497,'Cold limit','E53-strips.md')]:
    link(x,818,t,research+url)
c.showPage()
page(34,'More room on tall rectangles','Planar O(3)     /     E60–E61     /     Costs and margins refer to normalized stiffness.')
cap(150,'01     INTEGRATE THE DIFFERENCE FIRST')
badge(619,150,'ESTABLISHED')
row(36,179,['The stop-loss cost sums the excess above each charge threshold before taking',
            'positive parts. This preserves more cancellation and can only improve E59.'],588,11,18)
box(36,220,588,77,pale,6)
txt(54,249,'Cold limit below .050',16,'B',teal)
txt(54,277,'Width H/2 at fixed even twist length H ≥ 8. The threshold in β may grow with H.',11,'R',sub,width=550)
cap(337,'02     MARGIN LEFT AFTER THE STOP-LOSS COST')
badge(619,337,'CONTROL')
txt(36,367,'Sampled E55 comparison at β = 2',11,'B',ink)
for x,col,label in [(426,teal,'Tall'),(506,ochre,'Square')]:
    box(x,358,11,10,col)
    txt(x+17,367,label,10,'B',col)
for j,(length,tall,square) in enumerate([(4,.04484,.04412),(8,.06292,.04433),(16,.06867,.03925)]):
    y=393+54*j
    txt(36,y+21,'H = '+str(length),11,'M',ink)
    for i,(v,col) in enumerate([(tall,teal),(square,ochre)]):
        box(119,y+17*i,5550*v,13,col,2)
        txt(128+5550*v,y+11+17*i,'%.4f'%v,10,'M',col)
row(36,580,['The rotor comparison gives more room at larger sizes here. The directly measured',
            'loss can favor either geometry. The finite-temperature estimates carry sampling',
            'error. A proof must control the crossover as the rectangle grows.'],588,11,18)
cap(674,'03     A FAILED MATCH')
badge(619,674,'CONTROL')
row(36,709,['Matching the magnetization length can undo the directional cancellation.',
            'At H = 16 and β = 2 on the square route, the raw difference was −.0036.',
            'Restricting to the 58.5% overlap and matching length bins gave +.0766.',
            'At high temperature even exact matching can reverse the sign.'],588,11,18)
for x,t,url in [(36,'Tall comparison','E60-tall.md'),(193,'Rational bounds','check_tall.py'),
                (347,'Length matching','E61-magnet.md'),(510,'Aspect data','aspects.txt')]:
    link(x,818,t,research+url)
c.showPage()
c.save()
