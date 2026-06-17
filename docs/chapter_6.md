Chapter 6
(cid:2)
The Multi-Band k p Hamiltonian
for Heterostructures: Parameters
and Applications
StefanBirner
Abstract In this contribution all the various definitions of the k(cid:3)p parameters
available in the literature are summarized, and equations that relate them to each
other are provided. We believe that such a summary for both zinc blende and
wurtzite crystals on a few pages is very useful, not only for beginners but also
for experienced researchers that quickly want to look up conversion formulas.
Resultsofk(cid:3)pcalculationsforbulksemiconductorsareshownfordiamond,andfor
unstrainedandstrainedInAs.Severalexamplesofk(cid:3)pcalculationsforheterostruc-
tures are presented. They cover spurious solutions, a spherical quantum dot and
heterostructuresshowingtheuntypicaltype-IIandtype-IIIbandalignments.Finally,
self-consistent k(cid:3)p calculations of a two-dimensional hole gas in diamond for
differentsubstrateorientationsareanalyzed.Whereverpossible,thek(cid:3)presultsare
comparedtotight-bindingcalculations.Allthesecalculationshavebeenperformed
using the nextnano software (nextnano: The nextnano software can be obtained
fromhttp://www.nextnano.com;Birneretal.,IEEETrans.ElectronDev.54:2137–
2142, 2007). Therefore, this contribution provides some specific details that are
relevantforanumericalimplementationofthek(cid:3)pmethod.
S.Birner((cid:2))
WalterSchottkyInstituteandPhysicsDepartment,TechnischeUniversitätMünchen,Am
Coulombwall4,85748Garching,Germany
InstituteforNanoelectronics,TechnischeUniversitätMünchen,Arcisstr.21,80333München,
Germany
e-mail:stefan.birner@nextnano.com
M.EhrhardtandT.Koprucki(eds.),Multi-BandEffectiveMassApproximations, 193
LectureNotesinComputationalScienceandEngineering94,
DOI10.1007/978-3-319-01427-2__6,
©SpringerInternationalPublishingSwitzerland2014

194 S.Birner
6.1 The8-Bandk(cid:2)p Hamiltonianfor BulkMaterials
Comparedtothesingle-bandeffective-massmodel,amoreaccuratedescriptionof
the band structure can be obtained by using the multi-band k(cid:3)p method that has
been used since the 1950s. There are a number of differentk(cid:3)p models discussed
in the literature, e.g. [5,9,14,16,45,50]. They differ mainly in the number of
bandsconsideredandtheirtreatmentofstrainandspin-orbitinteraction.Themodel
thatconsidersupto14bandspredictsalmostperfectlythebulkbandstructurebut
the computationaleffort turns out to be nearly as large as for the empirical tight-
binding approach. In our numerical implementation, i.e. the nextnano software,
we make use of the 8-band model (e.g. [5]). It is a compromise between the
accuracyandthecomputationalcost,aswellasthenumberofrequired(andknown)
materialparameters.Thismodelincludesthelowestconductionbandandthethree
highest valence bands. All other remote bands are treated as perturbations. Spin-
orbitinteractionandstrainaretakenintoaccountassmallperturbations.
There are basically two ways in obtaining the bulk k(cid:3)p Hamiltonian matrix,
the first one is based on a perturbative approach pioneered by Dresselhaus,
Kip and Kittel [19], the second one is based on symmetry analysis (method of
invariants) introduced by Luttinger [40]. A few years ago, Foreman derived six-
[26]andeight-bandHamiltonians[27]fromBurt’sexactenvelopefunctiontheory
[12,13] forheterostructures.He showedthathisnonsymmetrizedHamiltonianfor
a homogeneousinfinite sample isconsistentto thebulk k(cid:3)p Hamiltonian,andthat
derivingtheheterostructureHamiltonianfromthebulkoneusingasymmetrization
procedureisincorrect(symmetrizedHamiltonian).Theseworkssolvedtheproblem
of operator ordering. The reason lies in the noncommutativity of the differential
operatorandthe(positiondependent)materialparameters.Wenotethatthepotential
energyterm ofBurt’sexactenvelopefunctionequationcontainsan extranonlocal
term (V .x;x0/) that has been neglected. In fact, using some approximations, it
nm
canbeshownthatthenonlocalpartdoesnotcontributeforslowlyvaryingenvelope
functions. At distances far away from a heterointerface the potential tends to a
constant,thelocalperiodicpotential,andthenonlocalcontributionissmall.Close
to heterointerfaces, Burt’s theory leads to two correction terms to the potential
function. Another view is that perturbative effects of material inhomogeneities
lead to so-calledinterface Hamiltonians.A derivationand discussion of the Burt–
Foreman theory is given in the recently published book by Lew Yan Voon and
Willatzen [36] whichadditionallyoffersa detaileddescriptionandcomprehensive
overviewon all the differentk(cid:3)p Hamiltoniansused in the literature for both bulk
andnanostructuredsemiconductors.
The key feature of the k(cid:3)p method is the envelope function ansatz based on
Bloch’s theorem, according to which the electron wave function in a crystal with
translational symmetries can be separated into an oscillating Bloch part which is
periodic over atomic distance and a smooth envelope function which varies on a
mesoscopicscale. Using Löwdinperturbationtheorythe rapidlyoscillating Bloch
functions can be eliminated from the electron Hamiltonian. Thus the resulting

6 TheMulti-Bandk(cid:3)pHamiltonianforHeterostructures:ParametersandApplications 195
electronHamiltonianonlycontainstheenvelopefunctions.Adetailedsummaryof
thek(cid:3)pmethodhasbeenpresentedin[2,58].
In the followingwe describethe k(cid:3)p Hamiltonianfor a bulksemiconductorbut
usethenotationsuitedforheterostructures.Theone-electronSchrödingerequation
reads
|         |     |     | .H  | 0 CH | so /(cid:2) nk | .x/DE n .k/(cid:2) | nk .x/ | (6.1) |
| ------- | --- | --- | --- | ---- | -------------- | ------------------ | ------ | ----- |
| (cid:5) |     |     |     |      | (cid:6)        |                    |        |       |
| p2      |     | „2  |     |      |                |                    |        |       |
.(cid:4)
CV .x/C (cid:9)rV/(cid:3)p (cid:2) .x/DE .k/(cid:2) .x/ ; (6.2)
| 2m  |     | 4m2c2 |     |     | nk  | n   | nk  |     |
| --- | --- | ----- | --- | --- | --- | --- | --- | --- |
| 0   |     | 0     |     |     |     |     |     |     |
where(cid:2) istheBlochfunction
nk
.x/Deik(cid:3)xu
|     |     |     | (cid:2) nk |     | nk .x/ | ;   |     | (6.3) |
| --- | --- | --- | ---------- | --- | ------ | --- | --- | ----- |
composed of the product of a plane wave eik(cid:3)x and the periodic Bloch factors
u .x/, n is the band index and k is a wave vector in the first Brillouin zone
nk
which corresponds to the periodicity of the potential energy V .x/. The operator
H so approximatelytakesintoaccounttherelativisticeffectofspin
„2
(cid:9)p/(cid:3)(cid:4)
|     |     | H so | D   | .rV |     | ;   |     | (6.4) |
| --- | --- | ---- | --- | --- | --- | --- | --- | ----- |
4m2c2
0
isthepotentialenergyterm,pisthemomentumoperatorand(cid:4)
| whereV |     |     |     |     |     |     |     | isthevector |
| ------ | --- | --- | --- | --- | --- | --- | --- | ----------- |
ofthePaulimatrices(cid:4) D.(cid:17) ;(cid:17) ;(cid:17) /T.IfweinserttheBlochfunction(cid:2) .x/into
|     |     | 1   | 2 3 |     |     |     |     | nk  |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
Eq.(6.2),weobtainaftercancelingtheplanewaveeik(cid:3)x
|     |     |     | (cid:2) |      |                | (cid:3)         |     |        |
| --- | --- | --- | ------- | ---- | -------------- | --------------- | --- | ------ |
|     |     |     | H0CH    | k CH | k(cid:3)p CHso | u nk .x/DEn.k/u |     | nk .x/ |
(6.5)
|     |      |     |     |     |     | !   |     |     |
| --- | ---- | --- | --- | --- | --- | --- | --- | --- |
| p2  | „2k2 |     |     | „2  |     |     |     |     |
„
CV .x/C C k(cid:3)pC .rV (cid:9)p/(cid:3)(cid:4) u .x/DEn.k/u .x/ ;
| 2m  | 2m  | m   |     | 4m2 c2 |     | nk  |     | nk  |
| --- | --- | --- | --- | ------ | --- | --- | --- | --- |
| 0   |     | 0 0 |     | 0      |     |     |     |     |
(6.6)
which is now written for the periodic Bloch spinor u .x/ only. Within our
nk
approximationwe consideronly the partof the spin-orbitinteractionHamiltonian
that is independentof k because the contributionof thek dependentpart is much
smaller.SolvingthisequationforkD0((cid:23)point)yieldstheBlochfactorsu j0 which
forma completeandorthonormalbasis. TheBlochfactoru isexpandedforany
nk
| valueofkusingtheknownBlochfactorsu |     |     |     |     | atthe(cid:23) | point |     |     |
| ---------------------------------- | --- | --- | --- | --- | ------------- | ----- | --- | --- |
j0
X8
|     |     | u   | .x/D | a   | .k/u | .x/ : |     | (6.7) |
| --- | --- | --- | ---- | --- | ---- | ----- | --- | ----- |
|     |     | nk  |      | j   | j0   |       |     |       |
jD1

| 196 |     |     |     |     |     |     |     | S.Birner |     |
| --- | --- | --- | --- | --- | --- | --- | --- | -------- | --- |
For our k(cid:3)p model, the index j goes from 1 to 8 for 8 (cid:9) 8 k(cid:3)p (one conduction
and three valence bands, including spin), and from 1 to 6 for 6 (cid:9) 6 k(cid:3)p (three
valence bands, including spin). However, in our algorithmic implementation for
6 (cid:9) 6k(cid:3)p it goes from 3 to 8 because in this case we use the same Hamiltonian
matrix(Eq.(6.10))andomittheindices1and2relatedtotheconductionband.
The band structure near the (cid:23) point is described by perturbationtheoryaround
kD0usinganumberofperturbationallydefinedparameters.The(cid:23) pointelectron
wavefunctionisexpandedintosandporbitalfunctions.Aperturbationmodelthat
includesthespin-orbitinteractionwhichisresponsibleforthesplitting(cid:6) between
so
the(cid:23) and(cid:23) valencebands,requiresabasisofeightso-calledBlochfunctions
| 7   | 8   |     |     |     |     |     |     |     |     |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
fjS "i; jS #i; jX "i; jY "i; jZ "i; jX #i; jY #i; jZ #ig ; (6.8)
where X, Y, Z are the p-type Bloch functions referring to the three principal
directionsinthecrystalandthearrowsdenotethespin.ThedesignationsS,X,Y,Z
refertothecorrespondingsymmetrypropertiesunderoperationsofthetetrahedral
group.Forheterostructures,theenvelopefunctions  thatcorrespondtotheBloch
functionsinEq.(6.8)aregivenby
|     |     | ˚   |       |       |       |       | (cid:16) |     |       |
| --- | --- | --- | ----- | ----- | ----- | ----- | -------- | --- | ----- |
|     |     |     | ;  ;  | ;  ;  | ;     | ;  ;  | :        |     | (6.9) |
|     |     | S"  | S# X" | Y"    | Z" X# | Y#    | Z#       |     |       |
Thestructureofthebulk8(cid:9)8k(cid:3)pHamiltonianoperatorH 0 withoutstrain and
withoutspin-orbitcouplinginthebasisofEq.(6.8)isgivenby
|       | jS "i | jS #i | jX "i | jY "i | jZ  | "i jX #i | jY #i | jZ #i |     |
| ----- | ----- | ----- | ----- | ----- | --- | -------- | ----- | ----- | --- |
| jS "i | H     | 0     |       | H     |     |          | 0     |       |     |
|       | cc    |       |       | cv    |     |          |       |       |     |
| jS #i | 0     | H cc  |       | 0     |     |          | H cv  |       |     |
jX "i
| jY "i | H   | 0   |     | H   |     |     | 0   |     | :   |
| ----- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
|       | vc  |     |     | vv  |     |     |     |     |     |
jZ "i
jX #i
| jY #i | 0   | H vc |     | 0   |     |     | H vv |     |     |
| ----- | --- | ---- | --- | --- | --- | --- | ---- | --- | --- |
jZ #i
(6.10)
Itdescribestheelectronsinthe(cid:23) 6 conductionband,orthe(cid:23) 7 or(cid:23) 8 valencebands.
Ourchoiceoforderingisduetothefactthatweareusingthesameroutineswithin
our algorithm for the setup of the 8(cid:9)8 and the 6(cid:9)6 Hamiltonian. In the latter
case,thefirsttworowsandthefirsttwocolumnsareignored.Forzincblende,H
vv
isgivenby

6 TheMulti-Bandk(cid:3)pHamiltonianforHeterostructures:ParametersandApplications 197
E c E gap + E v,av + 1/3Δ SO
E
gap
E
v
hh Δ SO E v,av
lh
so
0
Fig.6.1 Conduction(E )andvalenceband(E )alignmentinazincblendesemiconductor.The
c v
heavyhole(hh),lighthole(lh)andsplit-offhole(so)bandedgesareobtainedbyaddingthespin-
orbitHamiltoniantotheaveragevalencebandedgeenergyE
v;av
0 1
HvvD B B @
Ev;avC
2
„
m
2
0
k2
Ev;avC
2
„
m
2
0
k2 C C AC (6.11)
Ev;avC
2
„
m
2
0
k2
0 1
B
kxLkxCkyMkyCkzMkz kxNCkyCkyN(cid:5)kx kxNCkzCkzN(cid:5)kx
C
@ kyNCkxCkxN(cid:5)ky kxMkxCkyLkyCkzMkz kyNCkzCkzN(cid:5)ky A;
kzNCkxCkxN(cid:5)kz kzNCkyCkyN(cid:5)kz kxMkxCkyMkyCkzLkz
where E is the energyof the average of the three valence band edges, without
v;av
strainshiftsandwithouttakingspin-orbitsplitting intoaccount(see Fig.6.1).The
contributionofthefreeelectronterm
(cid:8) (cid:9)
„2 „2
k2 D k2Ck2 Ck2 (6.12)
2m 2m x y z
0 0
could in principle be incorporated into the L and M parameters. This will be
discussedfurtherbelow.Forwurtzitethesecondtermhastobereplacedby
0 1
k L k Ck M k CkM k k N C k Ck N(cid:2)k k N C k CkN(cid:2)k
B x 1 x y 1 y z 2 z x 1 y y 1 x x 2 z z 2 x C
@ k N C k Ck N(cid:2)k k M k Ck L k CkM k k N C k CkN(cid:2)k A:
y 1 x x 1 y x 1 x y 1 y z 2 z y 2 z z 2 y
kN C k Ck N(cid:2)k kN C k Ck N(cid:2)k k M k Ck M k CkL k
z 2 x x 2 z z 2 y y 2 z x 3 x y 3 y z 2 z
(6.13)
TheDKK(Dresselhaus–Kip–Kittel)parameters[19]L,M,NC,N(cid:5) caneither
be calculated from the appropriate matrix elements (see [30,36]) or from the
Luttingerparameters(cid:8) ,(cid:8) ,(cid:8) ,(cid:22) [2,5]
1 2 3

198 S.Birner
„2
LDF C2G D.(cid:5)(cid:8) (cid:5)4(cid:8) (cid:5)1/ (6.14)
1 2
2m
0
„2
M DH CH D.2(cid:8) (cid:5)(cid:8) (cid:5)1/ (6.15)
1 2 2 1
2m
0
„2 N „2
NC DF (cid:5)G D.(cid:5)3(cid:8) (cid:5).3(cid:22)C1// D (cid:5).3(cid:22)C1/ (6.16)
3
2m 2 2m
0 0
„2 N „2
N(cid:5) DH (cid:5)H D.(cid:5)3(cid:8) C.3(cid:22)C1// D C.3(cid:22)C1/ : (6.17)
1 2 3
2m 2 2m
0 0
Ask andk commuteinbulk,itholds
i j
„2
N DNCCN(cid:5) DF (cid:5)GCH (cid:5)H D(cid:5)6(cid:8) : (6.18)
1 2 3
2m
0
TheinverserelationsforF,G,H andH are
1 2
(cid:5) (cid:6)
1 1 4 „2 „2
F D .LC2NC/D (cid:5) (cid:8) (cid:5) (cid:8) (cid:5)2(cid:8) (cid:5)2(cid:22)(cid:5)1 D(cid:5)6(cid:17)
1 2 3
3 3 3 2m 2m
0 0
(6.19)
(cid:5) (cid:6)
1 1 4 „2 „2
G D .L(cid:5)NC/D (cid:5) (cid:8) (cid:5) (cid:8) C(cid:8) C(cid:22) D(cid:5)6ı (6.20)
1 2 3
3 3 3 2m 2m
0 0
(cid:5) (cid:6)
1 1 3 3 „2 „2
H D .M CN(cid:5)/D (cid:5) (cid:8) C(cid:8) (cid:5) (cid:8) C (cid:22) D(cid:5)6(cid:4) (6.21)
1 1 2 3
2 2 2 2 2m 2m
0 0
(cid:5) (cid:6)
1 1 3 3 „2
H D .M (cid:5)N(cid:5)/D (cid:5) (cid:8) C(cid:8) C (cid:8) (cid:5) (cid:22)(cid:5)1 ; (6.22)
2 1 2 3
2 2 2 2 2m
0
wheretheForemanparameters(cid:17),(cid:4) andı willbeintroducedfurtherbelow.Rather
than specifying the four parameters L, M, NC, N(cid:5), occasionally another set of
parameters L, M, N, K is specified, where K D (cid:5)
„2
2.3(cid:22) C 1/ [40]. The
2m0
parameters F, G, H and H are defined in [34]. There, also an additional fifth
1 2
Luttingerparameterq [40]relatedtospin-orbitsplittingisgivenwhichistypically
neglected, and also neglected in our work. The inverse relations for the Luttinger
parametersare
1 2m
0
(cid:8) D(cid:5) .LC2M/ (cid:5)1 (6.23)
1 3 „2
1 2m
0
(cid:8) D(cid:5) .L(cid:5)M/
2 6 „2
1 2m 1 2m
(cid:8) D(cid:5) .NCCN(cid:5)/ 0 D(cid:5) N 0
3 6 „2 6 „2
1 2m 1
(cid:22) D(cid:5) .NC(cid:5)N(cid:5)/ 0 (cid:5) ;
6 „2 3

6 TheMulti-Bandk(cid:3)pHamiltonianforHeterostructures:ParametersandApplications 199
and
|     | 1   |     | 2m  |     |
| --- | --- | --- | --- | --- |
0
| (cid:8) 1 D(cid:5) | .F C2GC2H      | 1 C2H      | 2 / (cid:5)1 | (6.24) |
| ------------------ | -------------- | ---------- | ------------ | ------ |
|                    | 3              |            | „2           |        |
|                    | 1              |            | 2m           |        |
| (cid:8) D(cid:5)   | .F C2G(cid:5)H | (cid:5)H / | 0            |        |
| 2                  |                | 1 2        | „2           |        |
6
|     | 1   | 2m  |     |     |
| --- | --- | --- | --- | --- |
0
| (cid:8) 3 D(cid:5) | .F (cid:5)GCH       | 1 (cid:5)H 2 / |             |     |
| ------------------ | ------------------- | -------------- | ----------- | --- |
|                    | 6                   |                | „2          |     |
|                    | 1                   | 2m             | 1           |     |
| (cid:22) D(cid:5)  | .F (cid:5)G(cid:5)H | CH /           | 0 (cid:5) : |     |
1 2
|     | 6   |     | „2 3 |     |
| --- | --- | --- | ---- | --- |
TheparameterH 2 issmallandthusitisoftenneglected,e.g.in[27].Thisleadsto
N(cid:5) (cid:14) M andNC D N (cid:5)N(cid:5) (cid:14) N (cid:5)M.Thisisexactlyequivalenttothecase
where(cid:22) isnotknown,andthereforeapproximatedby
| 1   | 2m 1 | 1   |     |     |
| --- | ---- | --- | --- | --- |
(cid:22) (cid:14)(cid:5) .N (cid:5)2M/ 0 (cid:5) D(cid:5) .(cid:8) (cid:5)2(cid:8) (cid:5)3(cid:8) C2/ ; (6.25)
|     |      | 1   | 2 3 |     |
| --- | ---- | --- | --- | --- |
| 6   | „2 3 | 3   |     |     |
whereN isdefinedinEq.(6.18).Usingthisdefinitionfor(cid:22),i.e.assumingH 2 D0,
Eqs.(6.16)and(6.17)canbeexpressedusingtheLuttingerparameters
„2
N(cid:5) (cid:14)H DM D.2(cid:8) (cid:5)(cid:8) (cid:5)1/ (6.26)
| 1   | 2 1 2m |     |     |     |
| --- | ------ | --- | --- | --- |
0
„2
NC DF (cid:5)G DN (cid:5)N(cid:5) (cid:14)N (cid:5)M D.(cid:5)6(cid:8) (cid:5).2(cid:8) (cid:5)(cid:8) (cid:5)1// : (6.27)
|     |     | 3   | 2 1 |     |
| --- | --- | --- | --- | --- |
2m 0
For the k(cid:3)p dispersion of bulk semiconductors without magnetic field, the contri-
butions of the term 3(cid:22) C 1 to NC (Eq.(6.16)) and N(cid:5) (Eq.(6.17)) effectively
cancel each other. Therefore, (cid:22) is not needed and can be ignored in this case,
suggesting to use only the parameter N for the bulk Hamiltonian. This misleads
toeffectivelyusingNC D N(cid:5) D N=2(Eq.(6.18)),apracticethatwasadoptedby
the whole k(cid:3)p community until the last decade. However, Foreman identified this
symmetrizedk(cid:3)pHamiltoniantobeincorrectforheterostructures[26],pointingout
thenoncommutativityofthemomentumandpositionoperatorsinheterostructures.
It is thus crucial to use the correct form of the nonsymmetrized k(cid:3)p Hamiltonian
which includes the correct definitions of NC and N(cid:5). In both cases the entire
matrixisHermitianwhereasinthesymmetrizedapproach,additionally,eachmatrix
elementisHermitian.ThesymmetrizedHamiltonianhasbeenderivedfromthebulk
k(cid:3)p Hamiltonian, whereas the nonsymmetrized version is based on Burt’s exact
envelope function theory for heterostructures [12], which has been extended by
Foreman to multi-band k(cid:3)p. For that reason it is usually called the Burt–Foreman
Hamiltonian[36].Ifthek(cid:3)pmaterialparametersdonotdependonposition,e.g.in
the case of a quantum well with infinite barriers, i.e. no material interfaces, both
symmetrizationsleadtothesameresultsinthecaseofzeromagneticfield.Ifoneis

| 200 |     |     |     |     |     |     |     | S.Birner |
| --- | --- | --- | --- | --- | --- | --- | --- | -------- |
onlyinterestedinthebulkk(cid:3)pdispersion,thereisnoneedtoexplicitlyuseNC
and
N(cid:5),andthusN canbeusedinstead(Eq.(6.18)).Unfortunately,inalotofarticles
in the last decades NC and N(cid:5) (and also (cid:22)) have been ignored and only N has
been used, which we now know is definitely not correct for heterostructures.The
noncommutativityoftheoff-diagonalmatrixelementshasalreadybeenpointedout
intheearlyworkofLuttinger[40],wherehederivedthemostgeneralformofthe
6(cid:9)6k(cid:3)pHamiltonianinthepresenceofanexternalhomogeneousmagneticfield.
Foremanintroducedanothersetofdimensionlessparameters(cid:17),(cid:4) andı[26]
|     | 1   | 2m 0 | 1   |     | 2m 0 | 1   |     |     |
| --- | --- | ---- | --- | --- | ---- | --- | --- | --- |
(cid:17) D(cid:5) F D(cid:5) .LC2NC/ (cid:14)(cid:5) ıC(cid:8) (6.28)
|         |            | „2  |             |            | „2  |                     |     |     |
| ------- | ---------- | --- | ----------- | ---------- | --- | ------------------- | --- | --- |
|         | 6          |     | 18          |            |     | 2                   |     |     |
|         | 1          | 2m  | 1           |            | 2m  | 3                   |     |     |
|         |            | 0   |             | CN(cid:5)/ | 0   |                     |     |     |
| (cid:4) | D(cid:5) H | 1   | D(cid:5) .M |            |     | (cid:14) ıC(cid:19) |     |     |
|         | 6          | „2  | 12          |            | „2  | 2                   |     |     |
|         | 1          | 2m  | 1           |            | 2m  | 1                   |     |     |
ı D(cid:5) G 0 D(cid:5) .L(cid:5)NC/ 0 (cid:14) .(cid:8) C(cid:8) (cid:5)3(cid:8) C1/;
|     |     |     |     |     |     | 1   | 2 3 |     |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
|     | 6   | „2  | 18  |     | „2  | 9   |     |     |
where(cid:8) and(cid:19)aredefinedas
1
|     |     |     | (cid:8) | D .(cid:8) | C(cid:8) / |     |     | (6.29) |
| --- | --- | --- | ------- | ---------- | ---------- | --- | --- | ------ |
3 2
2
1
|     |     |     | (cid:19)D | .(cid:8) | (cid:5)(cid:8) /: |     |     | (6.30) |
| --- | --- | --- | --------- | -------- | ----------------- | --- | --- | ------ |
|     |     |     |           | 2        | 3 2               |     |     |        |
The notation in Greek letters (cid:17), (cid:4) and ı is derived from the s, p, d (and f)
orbitalsoftheconstituentatoms.Here,thecontributionofthef orbitalsisneglected
which is equivalent to setting H D 0, i.e. approximating (cid:22) (Eq.(6.25)). The
2
inverserelationsshowhowtheLuttingerparameterscanbeexpandedtoreflectthe
symmetryoftheinteractionofthebands[36]
|     | 1   |     |     | 2m  |     |     |     |     |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
0
(cid:8) 1 (cid:14)(cid:5) .F C2GC2H 1 / (cid:5)1D2(cid:17) C4(cid:4) C4ı(cid:5)1 (6.31)
|         | 3               |                |     | „2  |                          |     |     |     |
| ------- | --------------- | -------------- | --- | --- | ------------------------ | --- | --- | --- |
|         | 1               |                |     | 2m  |                          |     |     |     |
| (cid:8) | (cid:14)(cid:5) | .F C2G(cid:5)H |     | / 0 | D(cid:17) (cid:5)(cid:4) | C2ı |     |     |
| 2       |                 |                | 1   |     |                          |     |     |     |
|         | 6               |                |     | „2  |                          |     |     |     |
|         | 1               |                |     | 2m  |                          |     |     |     |
0
| (cid:8)  | (cid:14)(cid:5) | .F (cid:5)GCH       | /   | D(cid:17) | C(cid:4) (cid:5)ı        |                 |     |     |
| -------- | --------------- | ------------------- | --- | --------- | ------------------------ | --------------- | --- | --- |
| 3        | 6               |                     | 1   | „2        |                          |                 |     |     |
|          | 1               |                     |     | 2m        | 1                        |                 | 1   |     |
| (cid:22) | (cid:14)(cid:5) | .F (cid:5)G(cid:5)H | /   | 0 (cid:5) | D(cid:17) (cid:5)(cid:4) | (cid:5)ı(cid:5) | :   |     |
1
|     | 6   |     |     | „2  | 3   |     | 3   |     |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
They are similar to Eq.(6.24), with the exception that the term H 2 has been
neglected. Consequently, the fourth parameter (cid:22) is not an independent parameter
here. It depends on the choice of (cid:17), (cid:4) and ı, or (cid:8) , (cid:8) and (cid:8) , respectively.
|     |     |     |     |     |     | 1   | 2 3 |     |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
The corresponding relation for (cid:22) in terms of the Luttinger parameters is given in
Eq.(6.25).Finally,welisttherelatedequationsfortheDKKparameters

6 TheMulti-Bandk(cid:3)pHamiltonianforHeterostructures:ParametersandApplications 201
„2
|     | LDF C2G | D.(cid:5)6(cid:17) | (cid:5)12ı/ |     | (6.32) |
| --- | ------- | ------------------ | ----------- | --- | ------ |
2m
0
„2
|     | NC DF (cid:5)G | D.(cid:5)6(cid:17) | C6ı/ |     |     |
| --- | -------------- | ------------------ | ---- | --- | --- |
2m 0
„2
|     | M (cid:14)H D(cid:5)6(cid:4) |     |     |     |     |
| --- | ---------------------------- | --- | --- | --- | --- |
1
2m 0
„2
|     | N(cid:5) (cid:14)H D(cid:5)6(cid:4) |     | :   |     |     |
| --- | ----------------------------------- | --- | --- | --- | --- |
1
2m
0
TheLuttingerparametersarebasedonthemethodofinvariantswhereastheDKK
parametersarebasedontheperturbationmethodforderivingthek(cid:3)pHamiltonian
matrix.Thisisthereasonforthevariousdefinitionsofk(cid:3)pparameters.
For the DKK parameters L, M, N, there is another frequently used definition
intheliterature(e.g.usedbyBir andPikus[7]andin[53]),alsocalledL,M,N,
which often causes confusion in the numerical values of the parameters and thus
even in some cases leading to incorrect use of parameters (see Sect.6.2.2). They
originally were used by Luttinger and Kohn [41]. There, they were termed A, B,
C,andshouldnotbe confusedwith A, B,C ofEqs.(6.137), (6.138)and(6.139).
ThesealternativeLK(Luttinger–Kohn)parameters,labeledwith superscript‘LK’,
read
|     |     | „2  |     | „2  |     |
| --- | --- | --- | --- | --- | --- |
LLK DALK
|     | DLC     | D.(cid:5)(cid:8) | (cid:5)4(cid:8)           | /    | (6.33) |
| --- | ------- | ---------------- | ------------------------- | ---- | ------ |
|     |         | 2m               | 1                         | 2 2m |        |
|     |         | 0                |                           | 0    |        |
|     |         | „2               |                           | „2   |        |
| MLK | DBLK DM | C                | D.2(cid:8) (cid:5)(cid:8) | /    | (6.34) |
|     |         | 2m               | 2                         | 1 2m |        |
|     |         | 0                |                           | 0    |        |
„2
| NLK | DCLK DNLKCCNLK(cid:5) |     | DN  | D(cid:5)6(cid:8) | (6.35) |
| --- | --------------------- | --- | --- | ---------------- | ------ |
3
2m 0
|     |     | (cid:5) |     | (cid:6) |     |
| --- | --- | ------- | --- | ------- | --- |
„2
| NLKC | DNC (cid:14)NLK(cid:5) | MLK(cid:5) |     | DN (cid:5)M | (6.36) |
| ---- | ---------------------- | ---------- | --- | ----------- | ------ |
2m 0
„2
| NLK(cid:5) | DN(cid:5) (cid:14)MLK(cid:5) |     |      |     |        |
| ---------- | ---------------------------- | --- | ---- | --- | ------ |
|            |                              |     | DM : |     | (6.37) |
2m
0
„2
Here, LLK and MLK are defined including the free electron term (see
2m0
Eq.(6.12)).ExpressingthemusingtheLuttingerparametersnowdiffersbecausethe
term ‘(cid:5)1’ that is present in Eqs.(6.14)and (6.15)has disappeared.Consequently,
the diagonal term „2 k2 must be omitted in H , i.e. the term E C „2 k2
|     |     |     | vv  | v;av |     |
| --- | --- | --- | --- | ---- | --- |
|     | 2m0 |     |     |      | 2m0 |
in Eq.(6.11) has to be replaced by E . The inverse relations for the Luttinger
v;av
parametersread

| 202       |          |          |            |          |        |     |          | S.Birner |
| --------- | -------- | -------- | ---------- | -------- | ------ | --- | -------- | -------- |
|           | 1        | (cid:2)  | (cid:3) 2m |          | 1      | 2m  |          |          |
|           |          | LLKC2MLK |            | 0        |        |     | 0        |          |
| (cid:8) 1 | D(cid:5) |          |            | D(cid:5) | .LC2M/ |     | (cid:5)1 | (6.38)   |
|           | 3        |          |            | „2       | 3      |     | „2       |          |
|           |          | (cid:2)  | (cid:3)    |          |        |     |          |          |
|           | 1        |          | 2m         | 1        |        | 2m  |          |          |
(cid:8) D(cid:5) LLK(cid:5)MLK 0 D(cid:5) .L(cid:5)M/ 0 (6.39)
| 2         |          |       | „2         |      |     | „2  |      |        |
| --------- | -------- | ----- | ---------- | ---- | --- | --- | ---- | ------ |
|           | 6        |       |            | 6    |     |     |      |        |
|           | 1        | 2m    | 1          | 2m   |     |     |      |        |
|           |          | NLK 0 |            | 0    |     |     |      |        |
| (cid:8) 3 | D(cid:5) |       | D(cid:5) N |      |     |     |      | (6.40) |
|           | 6        | „2    | 6          | „2   |     |     |      |        |
|           | 1        |       |            | 2m 1 | 1   |     | 2m 1 |        |
(cid:22) D(cid:5) .NLKC(cid:5)NLK(cid:5)/ 0 (cid:5) D(cid:5) .NC(cid:5)N(cid:5)/ 0 (cid:5) ; (6.41)
|     | 6   |     |     | „2 3 | 6   |     | „2 3 |     |
| --- | --- | --- | --- | ---- | --- | --- | ---- | --- |
wheretheformulafor(cid:8) 1 differsforthetwopossibledefinitionsoftheDKKorLK
parameters.The term‘(cid:5)1’in Eq.(6.38)showshowtheyare relatedto each other.
Therelationsfor(cid:8) , (cid:8) ,and(cid:22) correspondtotheonesgiveninEq.(6.23). Inorder
2 3
to avoid confusion,we recommendto providevaluesfor the Luttingerparameters
when publishing or comparingmaterial parameters, rather than the ambiguousL,
M,N parameters.
ForwurtzitetheRashba-Sheka-Pikus(RSP)parametersofthevalencebandA ,
1
A , A , A , A , A are similarto the Luttingerparametersin zincblende.TheA
| 2 3 | 4   | 5 6 |     |     |     |     |     | 7   |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
parameter that describes the k dependentspin-orbit splitting is usually neglected.
FromthosesixparametersonecanobtainthenineparametersL ,L ,M ,M ,M ,
|     |     |     |     |     |     |     | 1 2 | 1 2 3 |
| --- | --- | --- | --- | --- | --- | --- | --- | ----- |
NC,N(cid:5),NC,N(cid:5)
asfollows[25]
| 1 1 | 2   | 2   |            |         |     |     |     |     |
| --- | --- | --- | ---------- | ------- | --- | --- | --- | --- |
|     |     |     | „2 (cid:2) | (cid:3) |     |     |     |     |
CAQ
|     |     | L D  | A   | D(cid:5)6.(cid:17) |     | Cı/ |     | (6.42) |
| --- | --- | ---- | --- | ------------------ | --- | --- | --- | ------ |
|     |     | 1 2m |     | 5                  |     |     |     |        |
0
„2
|     |     | L D  | .A  | (cid:5)1/D(cid:5)6(cid:17) |     |     |     |     |
| --- | --- | ---- | --- | -------------------------- | --- | --- | --- | --- |
|     |     | 2 2m |     | 1                          | z   |     |     |     |
0
|     |     |     | (cid:2) | (cid:3) |     |     |     |     |
| --- | --- | --- | ------- | ------- | --- | --- | --- | --- |
„2
|     |     | M D | (cid:5)A | CAQ | D(cid:5)6ı |     |     |     |
| --- | --- | --- | -------- | --- | ---------- | --- | --- | --- |
|     |     | 1   |          | 5   |            |     |     |     |
2m 0
„2
|     |     | M D | AOD(cid:5)6(cid:4) |     |     |     |     |     |
| --- | --- | --- | ------------------ | --- | --- | --- | --- | --- |
2
2m
0
„2
|     |     | M 3 D | .A  | 2 (cid:5)1/D(cid:5)6(cid:4) | z   |     |     |     |
| --- | --- | ----- | --- | --------------------------- | --- | --- | --- | --- |
2m
0
|     |     |      | „2 (cid:2) | (cid:3)   |            |                      |           |     |
| --- | --- | ---- | ---------- | --------- | ---------- | -------------------- | --------- | --- |
|     |     | NC   |            | (cid:5)AQ |            |                      |           |     |
|     |     | D    | 3A         | 5 DN      | 1 (cid:5)M | 1 D(cid:5)6.(cid:17) | (cid:5)ı/ |     |
|     |     | 1 2m |            |           |            |                      |           |     |
0
|     |     |          | „2 (cid:2) | (cid:3) |     |            |     |     |
| --- | --- | -------- | ---------- | ------- | --- | ---------- | --- | --- |
|     |     | N(cid:5) |            | CAQ     |     |            |     |     |
|     |     | D        | (cid:5)A   |         | DM  | D(cid:5)6ı |     |     |
|     |     | 1 2m     |            | 5       | 1   |            |     |     |
0
|     |     |      | (cid:8) |              | (cid:9) |          |                   |     |
| --- | --- | ---- | ------- | ------------ | ------- | -------- | ----------------- | --- |
|     |     |      | „2 p    |              |         |          |                   |     |
|     |     | NC D |         | 2A (cid:5)AO | DN      | (cid:5)M | D(cid:5)6(cid:17) |     |
|     |     | 2 2m |         | 6            |         | 2 2      | xz                |     |
0
„2
|     |     | N(cid:5) D | AODM | D(cid:5)6(cid:4) | ;   |     |     |     |
| --- | --- | ---------- | ---- | ---------------- | --- | --- | --- | --- |
|     |     | 2          |      | 2                |     |     |     |     |
2m 0

6 TheMulti-Bandk(cid:3)pHamiltonianforHeterostructures:ParametersandApplications 203
whereweused
|     |     |     | AQDA | CA  | (cid:5)1 |     |     | (6.43) |
| --- | --- | --- | ---- | --- | -------- | --- | --- | ------ |
2 4
|     |     |     | AODA | CA  | (cid:5)1: |     |     | (6.44) |
| --- | --- | --- | ---- | --- | --------- | --- | --- | ------ |
1 3
Italsoholds
„2
DNCCN(cid:5)
|     | N   | 1   |     | DL 1 | (cid:5)M 1 D | 2A 5 D(cid:5)6(cid:17) |     | (6.45) |
| --- | --- | --- | --- | ---- | ------------ | ---------------------- | --- | ------ |
|     |     |     | 1 1 |      |              | 2m                     |     |        |
0
„2 p
DNCCN(cid:5)
|     | N   | 2   |     | D   | 2A 6 | D(cid:5)6(cid:17) xz (cid:5)6(cid:4) | :   | (6.46) |
| --- | --- | --- | --- | --- | ---- | ------------------------------------ | --- | ------ |
|     |     |     | 2 2 | 2m  |      |                                      |     |        |
0
The‘Foreman’parameters(cid:17),(cid:17) ,(cid:17) ,(cid:4),(cid:4) andı haveactuallybeenintroducedby
|     |     |     | z   | xz  | z   |     |     |     |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
MirelesandUlloa[42].TherelationN DL (cid:5)M isduetothesixfoldrotational
|     |     |     |     | 1   | 1   | 1   |     |     |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
symmetryoftheHamiltonian[17].Therelatedmatrixelementsaregivenin[36,42].
Thecontributionoftheterm‘(cid:5)1’(freeelectronterm)forL 1 ,L 2 ,M 1 ,M 2 andM 3
has the same origin as in the zinc blende case. Thus one should be careful when
comparingmaterial parametersbecause for wurtzite there are also two definitions
possible.TheinverserelationstoEq.(6.42)read[17,42]
2m
0
|     | A   | 1 D | L 2 C1D1(cid:5)6(cid:17) |     | z   |     |     | (6.47) |
| --- | --- | --- | ------------------------ | --- | --- | --- | --- | ------ |
„2
2m
|     | A   | D    | 0 M C1D1(cid:5)6(cid:4) |     |     |     |     | (6.48) |
| --- | --- | ---- | ----------------------- | --- | --- | --- | --- | ------ |
|     |     | 2 „2 | 3                       |     | z   |     |     |        |
2m
0
A 3 D .M 2 (cid:5)L 2 /D(cid:5)6.(cid:4) (cid:5)(cid:17) z / (6.49)
„2
|     |     | 2m  | 1   |     |     |     |     |     |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
A D 0 .L CM (cid:5)2M /D(cid:5)3(cid:17) (cid:5)6.ı(cid:5)(cid:4) / (6.50)
|     |     | 4   | 1   | 1   | 3   |     | z   |     |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
„2 2
|     |     | 2m   | 1           |     | 2m  | 1                   |     |        |
| --- | --- | ---- | ----------- | --- | --- | ------------------- | --- | ------ |
|     |     |      | 0           |     | 0   |                     |     |        |
|     | A   | D    | .L (cid:5)M | /D  |     | N D(cid:5)3(cid:17) |     | (6.51) |
|     |     | 5 „2 | 2 1         | 1   | „2  | 2 1                 |     |        |
p
|     |     | 2m  | 2   | 6   |     |     |     |     |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
0
|     | A   | D    | N   | D(cid:5)p | .(cid:4) Cı/: |     |     | (6.52) |
| --- | --- | ---- | --- | --------- | ------------- | --- | --- | ------ |
|     |     | 6 „2 | 2 2 |           |               |     |     |        |
2
Finally,the‘Foreman’parameterscanbeexpressedas
|     | 1   |     | 2m  | 1 2m |     | 1   |     |     |
| --- | --- | --- | --- | ---- | --- | --- | --- | --- |
(cid:17) D(cid:5) .L (cid:5)M / 0 D(cid:5) N 0 D(cid:5) A (6.53)
|          | 1          | 1        |              | 1   |     | 5   |     |        |
| -------- | ---------- | -------- | ------------ | --- | --- | --- | --- | ------ |
|          | 6          |          | „2           | 6   | „2  | 3   |     |        |
|          | 1 2m       | 0        | 1            |     |     |     |     |        |
| (cid:17) | D(cid:5) L | D(cid:5) | .A (cid:5)1/ |     |     |     |     | (6.54) |
| z        | 6 2        | „2       | 6 1          |     |     |     |     |        |

204 S.Birner
(cid:8) (cid:9)
1 2m 1 2m 1 p
(cid:17) D(cid:5) .N (cid:5)M / 0 D(cid:5) NC 0 D(cid:5) (cid:5)A (cid:5)A C 2A C1
xz 6 2 2 „2 6 2 „2 6 1 3 6
(6.55)
(cid:8) (cid:9)
1 p
D(cid:5) 2A (cid:5)AO
6
6
1 2m 1 2m 1 1
(cid:4) D(cid:5) M 0 D(cid:5) N(cid:5) 0 D(cid:5) .A CA (cid:5)1/D(cid:5) AO (6.56)
6 2 „2 6 2 „2 6 1 3 6
1 2m 1
0
(cid:4) D(cid:5) M D(cid:5) .A (cid:5)1/ (6.57)
z 6 3 „2 6 2
1 2m 1 1
ı D(cid:5) M 0 D(cid:5) .A CA (cid:5)A (cid:5)1/D(cid:5) .AQ(cid:5)A /: (6.58)
6 1 „2 6 2 4 5 6 5
H inEq.(6.10)isdefinedas
cc
H DE Ck A k Ck A k Ck A k (6.59)
cc c x c x y c y z c z
forzincblende,and
H DE Ck A k Ck A k Ck A k (6.60)
cc c x c2 x y c2 y z c1 z
for wurtzite, where E is the conduction band edge (without strain shifts). The
c
parameterA isdefinedasA D
„2
S andS isadimensionlessparameterdefined
c c 2m0
forzincblendeas[30]
!
1 X jhSjp jnij2
x
S D1C2F D 1C2 ; (6.61)
m E (cid:5)E
0 c n
n2B
wherethesummationisoverallbandsapartfromthevalencebands.Here,F should
notbeconfusedwiththeparameterF ofEq.(6.19).Incontrasttoourdefinitionof
the valence band parametersL, M, NC and N(cid:5), the conduction band parameter
A includesthefreeelectronterm
„2
whichcorrespondstothe‘1’inEq.(6.61).If
c 2m0
thefreeelectrontermwerenotincluded,thenitmustbeincludedexplicitlyintothe
H term,analogoustothefirstlineofEq.(6.11)forthevalencebandpartH .S
cc vv
canalsobeevaluatedthroughtheexperimentallydeterminedconductionbandmass
m atthe(cid:23) pointusingtherelation[38]
e
m 2E E m E C 2(cid:6)
S D 0 (cid:5) P (cid:5) (cid:2) P (cid:3) D 0 (cid:5)E g(cid:2)ap 3 so (cid:3) ; (6.62)
P
m 3E 3 E C(cid:6) m E E C(cid:6)
e gap gap so e gap gap so
where E is the (unstrained) band gap energy between the lowest conduction
gap
band edge and the highest valence band edge energy. If one wants to switch off
the coupling between electrons and holes, simply setting E D 0 eV leads to
P
an isotropic and parabolic energy dispersion for the electrons. In this case, the S

6 TheMulti-Bandk(cid:3)pHamiltonianforHeterostructures:ParametersandApplications 205
parameteristheinverseoftheeffectiveelectronmass,S D m0,givinganintuitive
me
meaningto thisk(cid:3)pparameter.In[54]thedimensionlessF parameter(Eq.(6.61))
isgivenforallzincblendematerials,whereF D.S (cid:5)1/=2.However,astheband
gapE gap istemperaturedependent,the nextnanosoftwareby defaultcalculatesS
directly from the actual band gap and the effective electron mass m , rather than
e
using the S parameter of the database. We notice that different definitions of the
S or A parameter occur in the literature depending on whether the free electron
c
termisincludedornot.Thusonehastobecarefulwhencomparingdifferentsetsof
„2
materialparameters.Forwurtzite,theparameterA isdefinedasA D S with
|     |     |     |     |     |     | ci  | ci  | 2m0 i |
| --- | --- | --- | --- | --- | --- | --- | --- | ----- |
indexi Df1;2g.Theindexi D1referstothedirectionparalleltothehexagonalc
axisandi D2tothedirectionsperpendiculartoit.ItholdsS i D1C2F i and[17]
|     | m   |          |          | E        | C2(cid:6)     |                   |     |        |
| --- | --- | -------- | -------- | -------- | ------------- | ----------------- | --- | ------ |
| S   | D 0 | (cid:5)E |          | gap      | 2             |                   |     | (6.63) |
| 1   |     | P1       |          |          |               |                   |     |        |
|     | m   | .E       | C(cid:6) | C(cid:6) | /.E C2(cid:6) | /(cid:5)2(cid:6)2 |     |        |
|     | e;k |          | gap 1    | 2        | gap           | 2                 | 3   |        |
/(cid:5)(cid:6)2
|     | m 0 |          | .E gap       | C(cid:6) 1 | C(cid:6) 2 /.E   | gap C(cid:6)  | 2                 |        |
| --- | --- | -------- | ------------ | ---------- | ---------------- | ------------- | ----------------- | ------ |
| S   | D   | (cid:5)E | (cid:14)     |            |                  |               | 3 (cid:15) :      | (6.64) |
| 2   | m   | P2       |              |            |                  |               | /(cid:5)2(cid:6)2 |        |
|     | e;? |          | E gap .E gap | C(cid:6)   | 1 C(cid:6) 2 /.E | gap C2(cid:6) | 2                 |        |
3
1(cid:6)
In the limit (cid:6) 1 D 0, (cid:6) 2 D (cid:6) 3 D so , the zinc blende result (Eq.(6.62)) is
3
obtained.
ThecouplingbetweenconductionandvalencebandsinEq.(6.10)isdefinedas
|     |     |     |     | (cid:2) |         | (cid:3) |     |        |
| --- | --- | --- | --- | ------- | ------- | ------- | --- | ------ |
|     |     |     | H D | HSX     | HSY HSZ | ;       |     | (6.65) |
|     |     |     | cv  | cv      | cv      | cv      |     |        |
and
0 1
HSX
vc
@ A
|     |     |     | H   | D   | HSY | :   |     | (6.66) |
| --- | --- | --- | --- | --- | --- | --- | --- | ------ |
|     |     |     |     | vc  | vc  |     |     |        |
HSZ
vc
Forzincblende,thecomponentsaregivenby
|     |     |     | HSX | Dk Bk | CiPk |     |     | (6.67) |
| --- | --- | --- | --- | ----- | ---- | --- | --- | ------ |
|     |     |     | cv  | y     | z    | x   |     |        |
HSY
|     |     |     |     | Dk z Bk | x CiPk | y   |     | (6.68) |
| --- | --- | --- | --- | ------- | ------ | --- | --- | ------ |
cv
|     |     |     | HSZ | Dk Bk | CiPk | ;   |     | (6.69) |
| --- | --- | --- | --- | ----- | ---- | --- | --- | ------ |
|     |     |     | cv  | x     | y    | z   |     |        |
and
|     |     |     | HSX | Dk Bk | (cid:5)ik | P   |     | (6.70) |
| --- | --- | --- | --- | ----- | --------- | --- | --- | ------ |
|     |     |     | vc  | z     | y         | x   |     |        |
|     |     |     | HSY | Dk Bk | (cid:5)ik | P   |     | (6.71) |
|     |     |     | vc  | x     | z         | y   |     |        |
|     |     |     | HSZ | Dk Bk | (cid:5)ik | P : |     | (6.72) |
|     |     |     | vc  | y     | x         | z   |     |        |

206 S.Birner
Forwurtzitetheyare
|     |     | HSX | D k B | k CiP k |     |     | (6.73) |
| --- | --- | --- | ----- | ------- | --- | --- | ------ |
|     |     | cv  | y     | 1 z 2 x |     |     |        |
HSY
|     |     |     | D k z B | 2 k x CiP 2 k y |     |     | (6.74) |
| --- | --- | --- | ------- | --------------- | --- | --- | ------ |
cv
|     |     | HSZ | D k B | k CiP k | ;   |     | (6.75) |
| --- | --- | --- | ----- | ------- | --- | --- | ------ |
|     |     | cv  | x     | 3 y 1   | z   |     |        |
and
|     |     | HSX | D k B | k (cid:5)ik P |     |     | (6.76) |
| --- | --- | --- | ----- | ------------- | --- | --- | ------ |
|     |     | vc  | z     | 1 y x         | 2   |     |        |
|     |     | HSY | D k B | k (cid:5)ik P |     |     | (6.77) |
|     |     | vc  | x     | 2 z y         | 2   |     |        |
HSZ
|     |     |     | D k y B | 3 k x (cid:5)ik z P | 1 : |     | (6.78) |
| --- | --- | --- | ------- | ------------------- | --- | --- | ------ |
vc
WenoticethatH isnottheHermitianconjugateofH becausetheoperatororder-
|     | vc  |     |     |     | cv  |     |     |
| --- | --- | --- | --- | --- | --- | --- | --- |
ing is different. This ordering is the one suggested by Foreman [27]. The correct
formof the inversionasymmetryparameter B has been derivedby Loehr[37]. B
is zero for materials that possess inversion symmetry as is the case for diamond-
type crystals. Zinc blende crystals do not have inversion symmetry, thus B ¤ 0.
This also applies to wurtzite crystals, thus B ¤ 0, B ¤ 0 and B ¤ 0.
|     |     |     |     | 1   | 2   |     | 3   |
| --- | --- | --- | --- | --- | --- | --- | --- |
For one-dimensionalsimulations, B only contributes for nonzero k vectors. It is
k
commonpracticeinthek(cid:3)pliteraturetoneglectthecontributionoftheBparameter.
However,thisinversionasymmetryparameterisresponsibleforaspin-splittingof
the bulk k(cid:3)p dispersion for the bands along directions other than Œ001(cid:10) and Œ111(cid:10),
where the splitting is suppressed by symmetry elements of the group of k [24]
(seeFig.6.9).ForheterostructurestheB parameterleadstoasplittingofthestates
for any direction of k , even if the structure itself has an inversion center, i.e.
k
no structural inversion asymmetry (SIA). In Sect.6.2.4, we present an example
(Fig.6.15).TheopticalmatrixparameterP (Kanemomentummatrixelement)that
mixestheconductionandvalencebandstatesisgivenby
s
|     |     | i„          |      |        | „2  |     |        |
| --- | --- | ----------- | ---- | ------ | --- | --- | ------ |
|     |     | P D (cid:5) | hSjp | x jXiD | E P |     | (6.79) |
|     |     | m           |      |        | 2m  |     |        |
|     |     |             | 0    |        | 0   |     |        |
2m
0
|     | E   | D   | P2 ; |     |     |     | (6.80) |
| --- | --- | --- | ---- | --- | --- | --- | ------ |
P „2
where the Kane parameter E is the energy equivalent to P, whose values are
P
usuallyaround22 eVforalmostallsemiconductors.Theyaresimilarforwurtzite
s
|     | i„        |           |     | „2   |     |     |        |
| --- | --------- | --------- | --- | ---- | --- | --- | ------ |
| P   | D (cid:5) | hSjp jZiD |     | E    |     |     | (6.81) |
| 1   |           | z         |     | P1   |     |     |        |
|     | m         |           |     | 2m 0 |     |     |        |
s
|     |           |                    |     | ˇ ˇ     |     |        |        |
| --- | --------- | ------------------ | --- | ------- | --- | ------ | ------ |
|     | i„        |                    |     | i„ ˝    | ˛   | „2     |        |
|     |           |                    |     | ˇ ˇ     |     |        |        |
| P 2 | D (cid:5) | hSjp x jXiD(cid:5) |     | S p y Y | D   | E P2 : | (6.82) |
|     | m         |                    |     | m       |     | 2m     |        |
0

6 TheMulti-Bandk(cid:3)pHamiltonianforHeterostructures:ParametersandApplications 207
Inbulk,P onlycontributesfornonzerokvectors,whereasforheterostructuresitis
| alsorelevantfork |     | k D0. |     |     |     |     |     |     |     |
| ---------------- | --- | ----- | --- | --- | --- | --- | --- | --- | --- |
Any algorithmic implementation of the k(cid:3)p Hamiltonian should be the one of
the wurtzite Hamiltonian.It implicitly containsthe zinc blendeand diamond-type
|                    |             |       |      |     |     |         | NC  | NC  |       |
| ------------------ | ----------- | ----- | ---- | --- | --- | ------- | --- | --- | ----- |
| cases by           | setting     | L D L | D L, | M D | M D | M D     | M,  | D   | D NC, |
|                    |             | 1 2   |      | 1   | 2   | 3       | 1   |     | 2     |
| N(cid:5) DN(cid:5) | DN(cid:5),P | DP    | DP,B | DB  | DB  | DB andS | DS  | DS. |       |
| 1                  | 2           | 1     | 2    | 1   | 2 3 |         | 1   | 2   |       |
Spin-Orbit Coupling. The relativistic effect of spin is approximately taken into
accountbyincludinganadditionaltermH intheSchrödingerequation(Eq.(6.4)).
so
Usingthedefinition
|     |     |                    | (cid:5) | (cid:6) |       |           |     |     |        |
| --- | --- | ------------------ | ------- | ------- | ----- | --------- | --- | --- | ------ |
|     |     |                    |         | „2      | ˝ ˇ   |           | ˇ ˛ |     |        |
|     |     |                    |         |         | ˇ     |           | ˇ   |     |        |
|     |     | (cid:6) D(cid:5)3i |         |         | X .rV | (cid:9)p/ | Z ; |     | (6.83) |
|     |     | so                 | 4m2c2   |         |       | y         |     |     |        |
0
we can write down the spin-orbitinteraction Hamiltonianfor zinc blende [32]. In
thebasisofEq.(6.8)itreads
|     |     |     | 0         |               |            |              | 1   |     |        |
| --- | --- | --- | --------- | ------------- | ---------- | ------------ | --- | --- | ------ |
|     |     |     |           | 0 0 0         | 0 0        | 0 0          | 0   |     |        |
|     |     |     | B         |               |            |              | C   |     |        |
|     |     |     | B         | 0 0 0         | 0 0        | 0 0          | 0 C |     |        |
|     |     |     | B         |               |            |              | C   |     |        |
|     |     |     | B         | 0 0 0(cid:5)i | 0          | 0 0          | 1 C |     |        |
|     |     |     | B         |               |            |              | C   |     |        |
|     |     |     | 1 B       | 0 0 i         | 0 0        | 0 0(cid:5)iC |     |     |        |
|     |     | H D | (cid:6) B |               |            |              | C ; |     | (6.84) |
|     |     | so  | soB       | 0 0 0         | 0 0        | (cid:5)1     | 0 C |     |        |
|     |     |     | 3 B       |               |            | i            | C   |     |        |
|     |     |     | B         |               |            |              | C   |     |        |
|     |     |     |           | 0 0 0         | 0 (cid:5)1 | 0 i          | 0   |     |        |
|     |     |     | B         |               |            |              | C   |     |        |
|     |     |     | @         |               |            |              | A   |     |        |
|     |     |     |           | 0 0 0         | 0 (cid:5)i | (cid:5)i 0   | 0   |     |        |
|     |     |     |           | 0 0 1         | i 0        | 0 0          | 0   |     |        |
where(cid:6) isthespin-orbitsplit-offenergy.Thespin-orbitHamiltonianmatrixcan
so
bediagonalizedifonechoosestheBlochbasis[38]
ˇ (cid:11)
ˇ
ˇ1 1
|     | ju  | "i Dˇ | ; DjS | "i  |     |     |     |     | (6.85) |
| --- | --- | ----- | ----- | --- | --- | --- | --- | --- | ------ |
e
2 2
|     |     | ˇ   | e (cid:11) |     |     |     |     |     |     |
| --- | --- | --- | ---------- | --- | --- | --- | --- | --- | --- |
ˇ
ˇ1 1
|     | ju  | e #i Dˇ | ;(cid:5) | DjiS #i |     |     |     |     |     |
| --- | --- | ------- | -------- | ------- | --- | --- | --- | --- | --- |
2 2
|     |     | ˇ   | e   |     |     |     |     |     |     |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
(cid:11)
|     |     | ˇ ˇ3  | 3        | 1     |        |     |     |     |     |
| --- | --- | ----- | -------- | ----- | ------ | --- | --- | --- | --- |
|     | ju  | "i Dˇ | ; D      | p j.X | CiY/"i |     |     |     |     |
|     | hh  | 2     | 2        | 2     |        |     |     |     |     |
|     |     | ˇ     | (cid:11) |       |        |     |     |     |     |
ˇ
|     |     | ˇ3    | 3        | i       |              |     |     |     |     |
| --- | --- | ----- | -------- | ------- | ------------ | --- | --- | --- | --- |
|     | ju  | #i Dˇ | ;(cid:5) | D p j.X | (cid:5)iY/#i |     |     |     |     |
|     | hh  | 2     | 2        |         |              |     |     |     |     |
2
ˇ (cid:11)
ˇ
|     |     | ˇ3  | 1   | i      |                  |     |            |     |     |
| --- | --- | --- | --- | ------ | ---------------- | --- | ---------- | --- | --- |
|     | ju  | iDˇ | ; D | p Œj.X | CiY/#i(cid:5)2jZ |     | "i(cid:10) |     |     |
lh1
|     |     | 2   | 2        | 6   |     |     |     |     |     |
| --- | --- | --- | -------- | --- | --- | --- | --- | --- | --- |
|     |     | ˇ   | (cid:11) |     |     |     |     |     |     |
ˇ
|     |     | ˇ3  | 1        | 1        |                  |     |            |     |     |
| --- | --- | --- | -------- | -------- | ---------------- | --- | ---------- | --- | --- |
|     | ju  | iDˇ | ;(cid:5) | D p Œj.X | (cid:5)iY/"iC2jZ |     | #i(cid:10) |     |     |
lh2
|     |     | 2   | 2   | 6   |     |     |     |     |     |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |

208 S.Birner
ˇ
(cid:11)
|     | ˇ ˇ1  | 1        | 1      |           |     |            |     |
| --- | ----- | -------- | ------ | --------- | --- | ---------- | --- |
| ju  | iDˇ   | ; D      | p Œj.X | CiY/#iCjZ |     | "i(cid:10) |     |
|     | so1 2 | 2        | 3      |           |     |            |     |
|     | ˇ     | (cid:11) |        |           |     |            |     |
ˇ
|     | ˇ1    | 1          | i             |                 |     |              |     |
| --- | ----- | ---------- | ------------- | --------------- | --- | ------------ | --- |
| ju  | iDˇ   | ;(cid:5) D | p Œj(cid:5).X | (cid:5)iY/"iCjZ |     | #i(cid:10) ; |     |
|     | so2 2 | 2          |               |                 |     |              |     |
3
leadingto the eigenstatesknownas heavy hole (hh),light hole (lh) and spin-orbit
split-off hole (so) with positive and negative angular momentum projection. The
prefactors are normalization constants and these linear combinations are known
as the angular momentum representation. The basis states for the electrons are
includedforcompleteness.Theyarenotaffectedbythespin-orbitinteraction.The
1(cid:6)
heavy and light holes are degenerate and their eigenvalues are , whereas the
|     |     |     |     |     |     | 3 so |     |
| --- | --- | --- | --- | --- | --- | ---- | --- |
eigenvalueofthesplit-offholeis(cid:5)2(cid:6) ).Hereweclassifiedthesixvalencestates
so
3
in terms of jJ;J i states with the use of the Clebsch–Gordan coefficients for the
z
angular momentum J D L C S and its z component [21]. L is the angular
|     |     | B   |     |     |     | B   |     |
| --- | --- | --- | --- | --- | --- | --- | --- |
momentum of the Bloch orbit and S is the spin. The terms ‘heavy’ and ‘light’
originatefromthedistinctcurvaturesoftheenergydispersionsofthesebands.For
nonzero k values, the states cannot be labeled any more as pure heavy, light and
split-off holes. Projecting the calculated solution in the basis of Eq.(6.8) onto the
basisgiveninEq.(6.85),determinesifthecorrespondingspinorsaredominatedby
thecharacterofaheavy,lightorsplit-offhole.Furtherdetailsaboutthebulkband
dispersion can be found for instance in [16]. As an example we provide the band
structureofInAsinFig.6.9.
For wurtzite, the spin-orbit interaction Hamiltonian in the basis of Eq.(6.8) is
givenby
|     | 0   |            |                   |                  |            | 1                 |        |
| --- | --- | ---------- | ----------------- | ---------------- | ---------- | ----------------- | ------ |
|     | 0   | 0 0        | 0                 | 0 0              | 0          | 0                 |        |
|     | B   |            |                   |                  |            | C                 |        |
|     | B0  | 0 0        | 0                 | 0 0              | 0          | 0 C               |        |
|     | B   |            |                   |                  |            | C                 |        |
|     | B0  | 0 0        | (cid:5)i(cid:6)   | 0 0              | 0          | (cid:6) C         |        |
|     | B   |            | 2                 |                  |            | 3 C               |        |
|     | B0  | 0 i(cid:6) | 0                 | 0 0              | 0          | (cid:5)i(cid:6) C |        |
| H   | DB  | 2          |                   |                  |            | 3C ;              | (6.86) |
| so  | B0  |            |                   |                  |            | C                 |        |
|     | B   | 0 0        | 0                 | 0 (cid:5)(cid:6) | 3 i(cid:6) | 3 0 C             |        |
|     | B   |            |                   |                  |            | C                 |        |
|     | B0  | 0 0        | 0 (cid:5)(cid:6)  | 0                | i(cid:6)   | 0                 |        |
|     |     |            |                   | 3                |            | 2 C               |        |
|     | @   |            |                   |                  |            | A                 |        |
|     | 0   | 0 0        | 0 (cid:5)i(cid:6) | (cid:5)i(cid:6)  | 0          | 0                 |        |
|     |     |            |                   | 3                | 2          |                   |        |
|     | 0   | 0 (cid:6)  | i(cid:6)          | 0 0              | 0          | 0                 |        |
3 3
with(cid:6) correspondingtothedirectionparalleltothehexagonalc axis, and(cid:6) to
| 2   |     |     |     |     |     |     | 3   |
| --- | --- | --- | --- | --- | --- | --- | --- |
the planeperpendicularto it. It isusually assumedthat (cid:6) D (cid:6) D 1(cid:6) , which
|     |     |     |     |     |     | 2 3 | so  |
| --- | --- | --- | --- | --- | --- | --- | --- |
3
actuallyyieldsthezincblendespin-orbitHamiltonian(Eq.(6.84)).
Crystal Field Splitting. In wurtzite we additionally have to consider the crystal
fieldsplitting,i.e.theenergysplittingproducedbytheanisotropyofthehexagonal
symmetry.InthebasisofEq.(6.8)itisgivenby

6 TheMulti-Bandk(cid:3)pHamiltonianforHeterostructures:ParametersandApplications 209
|     |     | 0    |               |         | 1    |     |        |
| --- | --- | ---- | ------------- | ------- | ---- | --- | ------ |
|     |     | 0 0  | 0 0           | 0 0     | 0 0  |     |        |
|     |     | B    |               |         | C    |     |        |
|     |     | B0 0 | 0 0 0         | 0       | 0 0C |     |        |
|     |     | B    |               |         | C    |     |        |
|     |     | B0 0 | (cid:6) 0 0   | 0       | 0 0C |     |        |
|     |     | B    | 1             |         | C    |     |        |
|     |     | B0   |               |         | 0C   |     |        |
|     | DB  | 0    | 0 (cid:6) 1 0 | 0       | 0 C  |     |        |
|     | H   |      |               |         |      | ;   | (6.87) |
|     | cr  | B0 0 | 0 0 0         | 0       | 0 0C |     |        |
|     |     | B    |               |         | C    |     |        |
|     |     | B    |               |         | C    |     |        |
|     |     | B0 0 | 0 0 0         | (cid:6) | 0 0C |     |        |
1
|     |     | @ 0 0 | 0 0 0 | 0 (cid:6) | 0 A |     |     |
| --- | --- | ----- | ----- | --------- | --- | --- | --- |
1
|     |     | 0 0 | 0 0 0 | 0   | 0 0 |     |     |
| --- | --- | --- | ----- | --- | --- | --- | --- |
where(cid:6) 1 D (cid:6) cr isthecrystalfieldsplittingenergywhichiszeroinbothdiamond
andzincblendematerials.
Withinthealgorithmofthenextnanoprogram,itissufficienttoonlyimplement
thewurtzitespin-orbitHamiltonian.Itincludesbothcrystalfieldsplittingandspin-
orbitcouplingandreads
|       | 0   |                           |                   |                   |              | 1                 |        |
| ----- | --- | ------------------------- | ----------------- | ----------------- | ------------ | ----------------- | ------ |
|       | 0   | 0 0                       | 0 0               | 0                 | 0            | 0                 |        |
|       | B   |                           |                   |                   |              | C                 |        |
|       | B 0 | 0 0                       | 0 0               | 0                 | 0            | 0 C               |        |
|       | B   |                           |                   |                   |              | C                 |        |
|       | B 0 | 0 (cid:6) (cid:5)i(cid:6) | 0                 | 0                 | 0            | (cid:6) C         |        |
|       | B   | 1                         | 2                 |                   |              | 3 C               |        |
|       | B 0 | 0i(cid:6)                 | (cid:6) 0         | 0                 | 0            | (cid:5)i(cid:6) C |        |
| H     | DB  | 2                         | 1                 |                   |              | 3C :              | (6.88) |
| so;cr | B   |                           |                   |                   |              | C                 |        |
|       | B 0 | 0 0                       | 0 0               | (cid:5)(cid:6)    | 3 i(cid:6) 3 | 0 C               |        |
|       | B   |                           |                   |                   |              | C                 |        |
|       | 0   | 0 0                       | 0 (cid:5)(cid:6)  | (cid:6)           | i(cid:6)     | 0                 |        |
|       | B   |                           |                   | 3 1               | 2            | C                 |        |
|       | @   |                           |                   |                   |              | A                 |        |
|       | 0   | 0 0                       | 0 (cid:5)i(cid:6) | 3 (cid:5)i(cid:6) | 2 (cid:6) 1  | 0                 |        |
|       | 0   | 0 (cid:6)                 | i(cid:6) 0        | 0                 | 0            | 0                 |        |
3 3
It implicitly includes the zinc blende case. The basis states that diagonalize this
wurtzitespin-orbitHamiltonianarenotthesameastheonesweusedbeforeinthe
zincblendecase(Eq.(6.85)).Theyare[17]
|     | jiS | "i  |     |     |     |     | (6.89) |
| --- | --- | --- | --- | --- | --- | --- | ------ |
jiS #i
1
|     | ju  | 1 "iD | (cid:5)p j.X | CiY/"i |     |     |     |
| --- | --- | ----- | ------------ | ------ | --- | --- | --- |
2
1
|     | ju  | "iD   | p j.X | (cid:5)iY/"i |     |     |     |
| --- | --- | ----- | ----- | ------------ | --- | --- | --- |
|     |     | 2     | 2     |              |     |     |     |
|     | ju  | 3 "iD | jZ "i |              |     |     |     |
1
|     | ju  | #iD | p j.X | (cid:5)iY/#i |     |     |     |
| --- | --- | --- | ----- | ------------ | --- | --- | --- |
4
2
1
|     | ju  | #iD | (cid:5)p j.X | CiY/#i |     |     |     |
| --- | --- | --- | ------------ | ------ | --- | --- | --- |
5
2
|     | ju  | #iD | jZ #i : |     |     |     |     |
| --- | --- | --- | ------- | --- | --- | --- | --- |
6

210 S.Birner
Afterdiagonalization,oneobtainsthefollowingeigenvalues[17]
E DE D(cid:6) C(cid:6) (6.90)
1 A 1 2
s
(cid:5) (cid:6)
(cid:6) (cid:5)(cid:6) (cid:6) (cid:5)(cid:6) 2
E DE D 1 2 C 1 2 C2(cid:6)2 (6.91)
2 B 2 2 3
s
(cid:5) (cid:6)
(cid:6) (cid:5)(cid:6) (cid:6) (cid:5)(cid:6) 2
E DE D 1 2 (cid:5) 1 2 C2(cid:6)2 ; (6.92)
3 C 2 2 3
whereA,BandCrefertotheheavyhole,lightholeandcrystalfieldsplit-offhole
energiesinwurtzite.Forzincblendeonehastoset(cid:6) D0and(cid:6) D (cid:6) D 1(cid:6) .
1 2 3 3 so
Thezincblendeeigenvaluescanfurtherbesimplifiedto
1
E DE DE DE D (cid:6) (6.93)
1 2 hh lh so
3
2
E DE D(cid:5) (cid:6) ; (6.94)
3 so so
3
whereheavyhole(hh)andlighthole(lh)aredegenerate.Theyareseparatedfrom
thesplit-offhole(so)bythespin-orbitsplittingenergy(cid:6) .Thusthevalenceband
so
edgesat(cid:23) andtheconductionbandedgesat(cid:23),LandXaredeterminedasfollows
E(cid:23) DE Cmax.E ;E /CE(cid:23) (6.95)
c v;av 1 2 gap
EL DE Cmax.E ;E /CEL (6.96)
c v;av 1 2 gap
EX DE Cmax.E ;E /CEX (6.97)
c v;av 1 2 gap
E DE CE (6.98)
hh v;av 1
E DE CE (6.99)
lh v;av 2
E DE CE ; (6.100)
so v;av 3
where we use the average of the three valence bands E as our reference point
v;av
(Fig.6.1). In fact, this reference is the average valence band edge energy in the
absence of spin-orbit (and crystal field) splitting. This definition is valid for both
zinc blende and wurtzite and is used to specify the valence band offset between
different materials on a global scale [52]. Very often, however, the valence band
offsetisinsteaddefinedasthedifferenceinenergywithrespecttothehighesthole
bandedgesbetweentwomaterials.
Modified k(cid:2)p Parameters. In a 6(cid:9)6 k(cid:3)p Hamiltonian all conduction bands are
consideredasaperturbation.In8(cid:9)8k(cid:3)ptheory,thelowestconductionbandisnow
includedin the k(cid:3)p Hamiltonianand not treated as a perturbationany more. Thus
therelatedmaterialparametersaredifferentin6(cid:9)6k(cid:3)pand8(cid:9)8k(cid:3)pHamiltonians.

6 TheMulti-Bandk(cid:3)pHamiltonianforHeterostructures:ParametersandApplications 211
NC, N(cid:5)
Therefore, the L, M, parameters in Eq.(6.11) must be replaced by the
modifiedDKKparametersL0,M0,NC0,N(cid:5)0 andN0 becausethelatterincludethe
nowrequiredcorrectionterm
|             | „2       | E       | P2    |         |
| ----------- | -------- | ------- | ----- | ------- |
| L0 D        | LC       | P DLC   |       | (6.101) |
|             | 2m       | E       | E     |         |
|             |          | 0 gap   | gap   |         |
| M0 D        | M        |         |       | (6.102) |
|             |          | „2 E    | P2    |         |
| NC0 D       | NCC      | P DNCC  |       | (6.103) |
|             | 2m       | 0 E gap | E gap |         |
| N(cid:5)0 D | N(cid:5) |         |       | (6.104) |
|             | „2       |         | P2    |         |
|             |          | E P     |       |         |
| N0 D        | N C      | DN C    | :     | (6.105) |
|             | 2m       | E       | E     |         |
|             |          | 0 gap   | gap   |         |
The correction term is temperature dependent because obviously the band gap
dependsontemperature.
NC, NC,
The modificationsof the L , L , N and N parametersfor wurtzite
|     | 1 2 | 1 2 1 | 2   |     |
| --- | --- | ----- | --- | --- |
have to be done in a similar manner [4], whereas the M , M , M , N(cid:5), N(cid:5)
|     |     |     | 1 2 | 3 1 2 |
| --- | --- | --- | --- | ----- |
parametersremainunchangedasinthecaseofzincblende
P2
|     | L0  | 1     |     |         |
| --- | --- | ----- | --- | ------- |
|     | D   | L 1 C |     | (6.106) |
|     | 1   | E     |     |         |
gap
P2
|     | L0 D | L C 2 |     | (6.107) |
| --- | ---- | ----- | --- | ------- |
2 2
E gap
P2
|     | NC0 | NCC 1 |     |         |
| --- | --- | ----- | --- | ------- |
|     | D   |       |     | (6.108) |
|     | 1   | 1 E   |     |         |
gap
P P
|     | NC0 | NCC 1 2 |     |         |
| --- | --- | ------- | --- | ------- |
|     | D   |         |     | (6.109) |
|     | 2   | 2 E     |     |         |
gap
P2
|     | N0 D | N C 1 |     | (6.110) |
| --- | ---- | ----- | --- | ------- |
1 1
E gap
P P
|     | N0 D | N C 1 2 : |     | (6.111) |
| --- | ---- | --------- | --- | ------- |
2 2
E
gap
FortheRSPparametersthemodificationsread[4]
E
|     | A0 DA | C P2 |     | (6.112) |
| --- | ----- | ---- | --- | ------- |
|     | 1 1   |      |     |         |
E gap
|     | A0 DA |     |     | (6.113) |
| --- | ----- | --- | --- | ------- |
|     | 2 2   |     |     |         |

212 S.Birner
E
| A0  |              | P2  |     |         |
| --- | ------------ | --- | --- | ------- |
|     | DA 3 (cid:5) |     |     | (6.114) |
| 3   | E            |     |     |         |
gap
1 E
| A0  |      | P1  |     |         |
| --- | ---- | --- | --- | ------- |
|     | DA C |     |     | (6.115) |
| 4   | 4 2E |     |     |         |
gap
1 E P1
| A0  | DA C |     |     | (6.116) |
| --- | ---- | --- | --- | ------- |
| 5   | 5 2E |     |     |         |
gap
p p
|     |        | 2 E | E   |         |
| --- | ------ | --- | --- | ------- |
| A0  |        | P1  | P2  |         |
|     | DA 6 C |     | ;   | (6.117) |
| 6   | 2      | E   |     |         |
gap
whereE P1 referstotheorientationparallelandE P2 perpendiculartothehexagonal
caxis.
Forzincblende,itholdsforthemodifiedLuttingerparameters[46]
|     |                           | 1 E P  |     |         |
| --- | ------------------------- | ------ | --- | ------- |
|     | (cid:8)0 D(cid:8) (cid:5) |        |     | (6.118) |
|     | 1 1                       |        |     |         |
|     |                           | 3E gap |     |         |
|     |                           | 1 E    |     |         |
|     | (cid:8)0 D(cid:8) (cid:5) | P      |     | (6.119) |
|     | 2 2                       |        |     |         |
|     |                           | 6E gap |     |         |
|     |                           | 1 E    |     |         |
|     | (cid:8)0 D(cid:8) (cid:5) | P      |     | (6.120) |
|     | 3 3                       |        |     |         |
6E
gap
|     |                  | 1 E |     |         |
| --- | ---------------- | --- | --- | ------- |
|     | (cid:22)0        | P   |     |         |
|     | D(cid:22)(cid:5) |     | :   | (6.121) |
6E
gap
Finally,welistthemodificationsoftheF,G,H 1 ,H 2 parameters
|     | „2   | E   | P2  |         |
| --- | ---- | --- | --- | ------- |
| F0  |      | P   |     |         |
| DF  | C    | DF  | C   | (6.122) |
|     | 2m E |     | E   |         |
|     | 0    | gap | gap |         |
G0
| DG    |     |     |     | (6.123) |
| ----- | --- | --- | --- | ------- |
| H0 DH |     |     |     | (6.124) |
1 1
H0
| DH  | ;   |     |     | (6.125) |
| --- | --- | --- | --- | ------- |
2 2
andForeman’s(cid:17),(cid:4) andıparameters
|     |                             | 1 E |     |         |
| --- | --------------------------- | --- | --- | ------- |
|     | (cid:17)0 D(cid:17) (cid:5) | P   |     | (6.126) |
6E
gap
|     | (cid:4)0 D(cid:4) |     |     | (6.127) |
| --- | ----------------- | --- | --- | ------- |
|     | ı0 Dı :           |     |     | (6.128) |

6 TheMulti-Bandk(cid:3)pHamiltonianforHeterostructures:ParametersandApplications 213
Forwurtzite,thelatteraremodifiedto
1 E
(cid:17)0 D (cid:17) (cid:5) P1 (6.129)
6E
gap
1 E
(cid:17)0 D (cid:17) (cid:5) P2 (6.130)
z z 6E
gap
p
1 E E
(cid:17)0 D (cid:17) (cid:5) P1 P2 (6.131)
xz xz 6 E
gap
(cid:4)0 D (cid:4) (6.132)
(cid:4)0 D (cid:4) (6.133)
z z
ı0 D ı : (6.134)
Thenextnanosoftwareprovidesfullflexibilityfortheuserwithrespecttochoice
ofk(cid:3)p parameters.The user caneither specifythe6(cid:9)6 k(cid:3)p L, M,N parameters
or the Luttinger parameters (cid:8) , (cid:8) , (cid:8) . The user can decide whether he wants to
1 2 3
include (cid:22) or if he wants to approximate (cid:22). The L0, M0, N0 parameters for 8(cid:9)8
k(cid:3)p canbespecifieddirectly,orcalculatedautomaticallyfromthe6(cid:9)6k(cid:3)pDKK
or Luttinger parameters taking into account the temperature dependentband gap.
Additionally,themodifiedLuttingerparametersfor8(cid:9)8k(cid:3)p(withorwithout(cid:22)0)can
beenteredinstead.TheusercanspecifytheS parameter,ortheprogramcalculates
S from the temperature dependent band gap and the effective electron mass. By
default,a rescalingof the k(cid:3)p parametersisnotperformed.However,the usercan
choosetorescaletheparametersautomaticallytoS D 0orS D 1(Eq.(6.158)or
Eq.(6.159), respectively). This is sometimes necessary in order to avoid spurious
solutions(seeSect.6.2.1).Inanycase,aconsistentsetofallk(cid:3)pparameters(DKK,
Luttinger,Foreman,:::) are written out, also the ones notspecified,includingthe
6(cid:9)6parametersif8(cid:9)8parametersarespecified.Thisgivesasmuchtransparency
aspossibletotheuser,especiallywhencomparingownresultswithcalculationsand
k(cid:3)p parametersof publishedwork byothers. Additionally,the bulk k(cid:3)p dispersion
along the [001], [110] and [111] directions is part of the output, so that the user
can checkwhetherthe energydispersionfora particularchoiceof k(cid:3)pparameters
is meaningful. This is important to check for e.g. alloys, if strain is present or
for rescaled k(cid:3)p parameters, or if spurious solutions are present. Finally, we also
output the calculated A, B, C parameters that have been used by Dresselhaus,
Kip and Kittel [19]. They are of no practicalrelevance for the nextnano software
because they only apply along certain symmetry directions in the Brillouin zone
where the energies are twofold degenerate, e.g. along the line from L to (cid:23) to X.
TheDKK(Dresselhaus–Kip–Kittel)equation[19]fortheenergydispersionofthe
holes is valid only for energies small compared to the spin-orbit splitting energy.
Nevertheless, they provide insight into the choice of k(cid:3)p parameters. From these
parameters,theenergydispersionfortheheavyandlightholesareobtained

| 214 |             |     |         |     |                |     |         | S.Birner |
| --- | ----------- | --- | ------- | --- | -------------- | --- | ------- | -------- |
|     |             |     | r       |     | (cid:8)        |     | (cid:9) |          |
|     | E .k/ DAk2C |     | B2k4CC2 |     | k2k2Ck2k2Ck2k2 |     |         | (6.135)  |
|     | hh          |     |         |     | x y            | y z | z x     |          |
r
|     |                   |     |         |     | (cid:8)        |     | (cid:9) |         |
| --- | ----------------- | --- | ------- | --- | -------------- | --- | ------- | ------- |
|     | E .k/ DAk2(cid:5) |     | B2k4CC2 |     | k2k2Ck2k2Ck2k2 |     | :       | (6.136) |
|     | lh                |     |         |     | x y            | y z | z x     |         |
TheanisotropyiscausedbyC.Thereforetheconstantenergysurfacesinreciprocal
kspaceare‘warpedspheres’andshowacubicsymmetry.Thisdeviationfromthe
sphericalsymmetryisadirectconsequenceofthecubiccrystalsystem.IfC iszero,
then the energy dispersion is isotropic (spherical approximation). If both, B and
C are nonzero, the dispersion is nonparabolic. Both, A and B are negative with
diamondbeing an exception,accordingto Yu andCardona [56], althoughthere is
stilluncertaintyinthechoiceofparametersfordiamond(seeSect.6.2.5).A,B and
C arerelatedtotheLuttingerandDKKparametersasfollows
|     |                  | „2   | LC2M |     | „2  |     |     |         |
| --- | ---------------- | ---- | ---- | --- | --- | --- | --- | ------- |
|     | AD(cid:5)(cid:8) |      | D    |     | C   |     |     | (6.137) |
|     |                  | 1 2m |      | 3   | 2m  |     |     |         |
|     |                  |      | 0    |     | 0   |     |     |         |
„2
L(cid:5)M
|     | B D(cid:5)2(cid:8) |      | D   |     |     |     |     | (6.138) |
| --- | ------------------ | ---- | --- | --- | --- | --- | --- | ------- |
|     |                    | 2 2m |     | 3   |     |     |     |         |
0
|     |     |                         |         | (cid:5) (cid:6) |                          |     |     |         |
| --- | --- | ----------------------- | ------- | --------------- | ------------------------ | --- | --- | ------- |
|     |     | (cid:2)                 | (cid:3) |                 | 2                        |     |     |         |
|     |     |                         |         | „2              | 1                        |     |     |         |
|     | C2  | (cid:8)2(cid:5)(cid:8)2 |         |                 | .N2(cid:5).L(cid:5)M/2/: |     |     |         |
|     | D12 |                         |         |                 | D                        |     |     | (6.139) |
|     |     | 3                       | 2       | 2m              | 3                        |     |     |         |
0
„2
Usually, the A, B, C and L, M, N parameters are given in units, and the
2m0
Luttinger parameters in dimensionless units although some authors use different
„2
conventions,e.g.atomicunitswhere leadstoa factorof1=2inthe equations.
2m0
AlsooppositesignconventionsforA,B,C areused,thusveryoftenonlyjAj,jBj,
jCjarelisted,andinfactonlythesignofA,whichisobvious,isrelevant.IfAand
B aredefinedasinEqs.(6.135)and(6.136),itisclearthatAmustbenegative,but
|              |      | notdeterminedfromB2 |     |     |     | orC2, |                         |     |
| ------------ | ---- | ------------------- | --- | --- | --- | ----- | ----------------------- | --- |
| thesignsforB | andC | are                 |     |     |     |       | respectively.Therefore, |     |
fortheinverserelationsitisnotsoobvioustoassignthecorrectsignto(cid:8) and(cid:8) ,
2 3
| asthesignsforB | andC | arenotwelldefined |     |     |     |     |     |     |
| -------------- | ---- | ----------------- | --- | --- | --- | --- | --- | --- |
2m
|     |     | (cid:8) | D (cid:5)A | 0   |     |     |     | (6.140) |
| --- | --- | ------- | ---------- | --- | --- | --- | --- | ------- |
1
„2
|     |     |     | B   | 2m  |     |     |     |     |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
0
|     |     | (cid:8)  | D (cid:5) |      |                |         |     | (6.141) |
| --- | --- | -------- | --------- | ---- | -------------- | ------- | --- | ------- |
|     |     | 2        |           | 2 „2 |                |         |     |         |
|     |     |          | (cid:5)   |      | (cid:6)(cid:5) | (cid:6) |     |         |
|     |     |          | B2        | C2   |                | 2       |     |         |
|     |     |          |           |      | 2m 0           |         |     |         |
|     |     | (cid:8)2 | D         | C    |                | :       |     | (6.142) |
|     |     | 3        |           | 4 12 | „2             |         |     |         |
Usually for all cubic group IV, III–V and II–VI materials that we included in
the nextnano database, all three 6(cid:9)6 k(cid:3)p Luttinger parameters are positive. The
only exceptions from this rule, that we are aware of, are the group IV materials

6 TheMulti-Bandk(cid:3)pHamiltonianforHeterostructures:ParametersandApplications 215
C (diamond), Sn and the II–VI materials HgS, HgSe and HgTe. For all these
materials apart from diamond all three Luttinger parameters are negative. Apart
from diamond, all have an unusual band structure having either a zero band gap
oranegativebandgap.FordiamondseveralsetsofLuttingerparametersexist(see
Sect.6.2.5).ThesignsoftheLuttingerparametersvaryamongthesesets.Apossible
reason for this is, to our believe, thatsome of the Luttingerparametershave been
calculatedfromA,B andC.
It is often convenient to know estimates of effective masses in particular
directions or averaged over all directions. They can be obtained by projection of
theangularmomentumoperatorsontoacoordinatesystemthatcontainsthedesired
direction.Withinthenextnanosoftware,wewriteouttheeffectiveheavyandlight
holemassesalongthe[001],[110]and[111]directions.Theycanbeextractedfrom
theLuttingerparameters[31,54]
|     | m             |                 |     | 2m           |         |
| --- | ------------- | --------------- | --- | ------------ | ------- |
|     | 0             |                 |     | 0            |         |
|     | D(cid:8)      | (cid:5)2(cid:8) | D   | .(cid:5)ACB/ | (6.143) |
|     | mŒ001(cid:10) | 1               | 2   | „2           |         |
hh
|     | m             |           |     | 2m                   |         |
| --- | ------------- | --------- | --- | -------------------- | ------- |
|     | 0 D(cid:8)    | C2(cid:8) | D   | 0 .(cid:5)A(cid:5)B/ | (6.144) |
|     |               | 1         | 2   |                      |         |
|     | mŒ001(cid:10) |           |     | „2                   |         |
lh
m
0
|     | D(cid:8) | 1 (cid:5)2(cid:8) | 3   |     | (6.145) |
| --- | -------- | ----------------- | --- | --- | ------- |
mŒ111(cid:10)
hh
m
0
|     | D(cid:8) | 1 C2(cid:8) | 3   |     | (6.146) |
| --- | -------- | ----------- | --- | --- | ------- |
mŒ111(cid:10)
lh
|     | m             |         | 1                  |     |         |
| --- | ------------- | ------- | ------------------ | --- | ------- |
|     | 0 D(cid:8)    | (cid:5) | .(cid:8) C3(cid:8) | /   | (6.147) |
|     |               | 1       | 2                  | 3   |         |
|     | mŒ110(cid:10) |         | 2                  |     |         |
hh
|     | m   |     | 1   |     |     |
| --- | --- | --- | --- | --- | --- |
0
|     | D(cid:8)      | C   | .(cid:8) C3(cid:8) | / : | (6.148) |
| --- | ------------- | --- | ------------------ | --- | ------- |
|     | mŒ110(cid:10) | 1   | 2 2                | 3   |         |
lh
Also the isotropic,averagedheavy,lightand split-offhole masses can be derived.
Forthelatter,twoapproximationsarecommonlyemployed[54,56].Thefirstoneis
|     |     | (cid:5) |            | (cid:5) (cid:6)(cid:6) |         |
| --- | --- | ------- | ---------- | ---------------------- | ------- |
| m   | 2m  |         |            | 2C2                    |         |
|     | 0   | 0       |            |                        |         |
|     | D   |         | (cid:5)ACB | 1C                     | (6.149) |
| m   |     | „2      |            | 15B2                   |         |
hh;av
|     |     | (cid:5) |     | (cid:5) (cid:6)(cid:6) |     |
| --- | --- | ------- | --- | ---------------------- | --- |
2C2
| m   | 0 2m | 0   |                  |      |         |
| --- | ---- | --- | ---------------- | ---- | ------- |
|     | D    |     | (cid:5)A(cid:5)B | 1C   | (6.150) |
| m   |      | „2  |                  | 15B2 |         |
lh;av
| m   | 0        |         | E P     | (cid:6) so |         |
| --- | -------- | ------- | ------- | ---------- | ------- |
|     | D(cid:8) | (cid:5) |         | :          | (6.151) |
| m   |          | 1 3E    | .E      | C(cid:6) / |         |
|     | so;av    |         | gap gap | so         |         |
ThesecondoneusesinsteadofEqs.(6.149)and(6.150)

| 216 |     |     |             |     |      |     |     |     | S.Birner |
| --- | --- | --- | ----------- | --- | ---- | --- | --- | --- | -------- |
|     |     |     |             |     |      | r   |     | !!  |          |
|     | m   |     | 2m          | 2   |      | 3   | 4C2 |     |          |
|     |     | 0 D | 0 (cid:5)AC |     | B 1C |     | 1C  |     | (6.152)  |
|     | m   |     | „2          | 5   |      | 2   | 9B2 |     |          |
hh;av
|     |     |     |                 |     |      | r   |     | !!  |         |
| --- | --- | --- | --------------- | --- | ---- | --- | --- | --- | ------- |
|     | m   |     | 2m              | 2   |      | 3   | 4C2 |     |         |
|     |     | 0   | 0               |     |      |     |     |     |         |
|     |     | D   | (cid:5)A(cid:5) |     | B 1C |     | 1C  | :   | (6.153) |
|     | m   |     | „2              | 5   |      | 2   | 9B2 |     |         |
lh;av
Both approximations become identical if C D 0, corresponding to negligible
warping[56].
Finally,we remarkthatit is sometimes usefulto comparethe numericalimple-
mentationofthek(cid:3)pHamiltoniantoanalyticalornumericalsingle-band(‘effective-
mass’) results at k D 0, where the energy dispersion is isotropic and parabolic,
and described by an effective mass m. By setting E D 0 eV, one decouplesthe
P
electronsfromtheholes.Thenthe8(cid:9)8k(cid:3)pHamiltonianeffectivelybecomesa6(cid:9)6
k(cid:3)pHamiltonianfortheholesandasingle-bandHamiltonianfortheelectrons,the
latterbeingtwofolddegenerateduetospin.Tobeconsistent,onethenhastousethe
6(cid:9)6k(cid:3)pparametersfortheholes(L,M,NC,N(cid:5)ratherthanL0,M0,NC0,N(cid:5)0),
and the parabolic single-band effective mass m of the electron. This is achieved
e
m0.
by setting S D To obtain a dispersion for the holesthat is both isotropic and
me
parabolic, it requires us to set L D M, NC D 0 and N(cid:5) D 0 which implies
(cid:5)1,orsettingF
N D 0.Thisisequivalenttosetting(cid:8) D (cid:8) D 0,and(cid:22) D D G
|     |     |     |     | 2   | 3   |     |     | 3   |     |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
andH DH D 3F.Forinstance,ifwewanttoachieveadispersioncorresponding
| 1   | 2   |     |     |     |     |     |     |     |     |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
2
toaneffectivemassofm D0:5m foreachofthethreeholebands,wherethesplit-
|     |     | h   |     | 0   |     |     |     |     |     |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
offbandisseparatedfromthedegenerateheavyandlightholebandenergiesbythe
spin-orbitsplittingenergy(cid:6) so ,ourk(cid:3)pparametersmustbegivenby
| (cid:129) (cid:8) D m0 | D2,(cid:8) | D(cid:8) | D0,(cid:22) | D(cid:5)1 | or  |     |     |     |     |
| ---------------------- | ---------- | -------- | ----------- | --------- | --- | --- | --- | --- | --- |
| 1 mh                   |            | 2 3      |             | 3         |     |     |     |     |     |
(cid:129) LDM D.(cid:5)(cid:8) (cid:5)1/ „2 D(cid:5)3 „2 ,NC D0,N(cid:5) D0or
1
|                |            | 2m0 |      | 2m0 |           |      |     |     |     |
| -------------- | ---------- | --- | ---- | --- | --------- | ---- | --- | --- | --- |
|                | L          | „2  |      | L   | D(cid:5)3 | „2   |     |     |     |
| (cid:129) F DG | D D(cid:5) | ,H  | 1 DH | 2 D |           | .    |     |     |     |
|                | 3          | 2m0 |      | 2   |           | 22m0 |     |     |     |
(cid:129) (FortheForemanparametersitfollows (cid:17) D ı D 1=6and(cid:4) D 1=4.However,
theyimplicitlyassumeH D0.Thisisdefinitelynotthecaseherebecausenow
2
| H 2 ¤0anditscontributionisevenlargerthantheoneofF |     |     |     |     |     |     |     | orG.) |     |
| ------------------------------------------------- | --- | --- | --- | --- | --- | --- | --- | ----- | --- |
Theseconditionsarevalidforbulk.Theyarealsovalidforheterostructuresbecause
wespecifiedfourparameters,exceptfortheForemanparameters.Forbulk(without
magnetic field), it is sufficient to specify only three parameters, and thus we can
also use the Foreman parameters. To obtain an isotropic dispersion for the holes,
it requiresus to set N D L(cid:5)M, i.e. NC D L(cid:5)2M and N(cid:5) D M (spherical
approximation).Thisisequivalenttosetting(cid:8) D(cid:8) ,leadingto
|     |     |     |     |     | 2   | 3   |     |     |     |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
|     |     | 1   |     | 2m  | 1   | 1   |     |     |     |
0
(cid:22) D(cid:5) .L(cid:5)3M/ (cid:5) D(cid:5) .(cid:8) 1 (cid:5)5(cid:8) 2 C2/ : (6.154)
|     |     | 6   |     | „2  | 3   | 3   |     |     |     |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
Forinstance,settingM D0,N DL,i.e.NC DLandN(cid:5) D0yieldsanisotropic
dispersion.Thisisequivalentto(cid:8) D (cid:8) D 1.(cid:8) C1/ D (cid:5)1L2m0.Thespherical
|                                               |     |     |     | 2   | 3   | 1          |     | „2  |     |
| --------------------------------------------- | --- | --- | --- | --- | --- | ---------- | --- | --- | --- |
|                                               |     |     |     |     | 2   |            |     | 6   |     |
| approximationisalsoobtainedbyreplacing(cid:8) |     |     |     |     |     | and(cid:8) | by  |     |     |
|                                               |     |     |     |     | 2   | 3          |     |     |     |

6 TheMulti-Bandk(cid:3)pHamiltonianforHeterostructures:ParametersandApplications 217
1
|     |     |     | (cid:8)O D .2(cid:8) 2 | C3(cid:8) 3 /: |     | (6.155) |
| --- | --- | --- | ---------------------- | -------------- | --- | ------- |
5
| Replacing(cid:8) | and(cid:8) | by  |     |     |     |     |
| ---------------- | ---------- | --- | --- | --- | --- | --- |
2 3
1
|     |     |     | (cid:8)Q D .(cid:8) 2 | C(cid:8) 3 /; |     | (6.156) |
| --- | --- | --- | --------------------- | ------------- | --- | ------- |
2
yieldstheaxialapproximation,whichischaracterizedbyacylindricalsymmetryof
theHamiltonian,i.e.axialsymmetryinthe.x;y/plane.
IfitholdsL D M (orN D 0),i.e.NC D (cid:5)M D (cid:5)LandN(cid:5) D M D L,the
hole dispersion is both isotropic and parabolic. This is equivalentto setting (cid:8) D
2
(cid:8) 3 D0,leadingto
|     | 1   | 2m 1 | 1   | 2m  | 1 1 |     |
| --- | --- | ---- | --- | --- | --- | --- |
(cid:22) D L 0 (cid:5) D(cid:5) .(cid:8) C2/D(cid:5)F 0 (cid:5) D6(cid:17) (cid:5) : (6.157)
1
|     | 3   | „2 3 | 3   | „2  | 3 3 |     |
| --- | --- | ---- | --- | --- | --- | --- |
„2
If (cid:8) 1 is given,the foursets of parametersare relatedthroughL D .(cid:5)(cid:8) 1 (cid:5)1/ ,
2m0
F D(cid:5)1Land(cid:17) D L 2m0.InthiscaseitholdsG D(cid:5)2F D 2L,H D(cid:5)3F DL
|     |     | „2  |     |     | 1   |     |
| --- | --- | --- | --- | --- | --- | --- |
|     | 3   | 18  |     |     | 3   |     |
and H D 0. The consistent Foreman parameters are ı D (cid:5)2(cid:17) D (cid:5)1L2m0 and
|     | 2   |     |     |     |     | 9 „2 |
| --- | --- | --- | --- | --- | --- | ---- |
(cid:4) D(cid:5)3(cid:17) D (cid:5)1L2m0,implicitlyassumingH D0.Fortheseconditionsitfurther
|     |     | 6 „2 |     | 2   |     |     |
| --- | --- | ---- | --- | --- | --- | --- |
„2
| holdsAD(cid:5)(cid:8) |     | ,andB | DC2 D0. |     |     |     |
| --------------------- | --- | ----- | ------- | --- | --- | --- |
12m0
TemperatureDependentk(cid:2)pParameters.
Thefollowing8(cid:9)8k(cid:3)pparametersare
temperaturedependentbecausetheydependonthebandgapE atthe(cid:23) point.
gap
(cid:129) Zincblende
– S (Eq.(6.62))
L0, NC0, N0
| – the | modified | DKK | parameters |     | (Eqs.(6.101), | (6.103), |
| ----- | -------- | --- | ---------- | --- | ------------- | -------- |
(6.105))
– themodifiedLuttingerparameters(cid:8)0,(cid:8)0,(cid:8)0,(cid:22)0(Eqs.(6.118),(6.119),(6.120),
1 2 3
(6.121))
| – themodifiedForemanparameter(cid:17)0 |     |     | (Eq.(6.126)) |     |     |     |
| -------------------------------------- | --- | --- | ------------ | --- | --- | --- |
F0(Eq.(6.122))
–
– If the k(cid:3)p parameters are rescaled, also the Kane parameter E (Eq.(6.158)
P
or Eq.(6.159), respectively) is affected, and consequently also the Kane
| momentummatrixelementP |     |     | (Eq.(6.79)). |     |     |     |
| ---------------------- | --- | --- | ------------ | --- | --- | --- |
(cid:129) Wurtzite
| – S | ,S (Eqs.(6.63), |     | (6.64)) |     |     |     |
| --- | --------------- | --- | ------- | --- | --- | --- |
|     | 1 2             |     |         |     |     |     |
– the modified DKK parameters L0, L0, NC0, NC0, N0, N0 (Eqs.(6.106),
|     |     |     | 1   | 2 1 | 2 1 2 |     |
| --- | --- | --- | --- | --- | ----- | --- |
(6.107),(6.108),(6.109),(6.110),(6.111))
– the modified RSP parameters A0, A0, A0, A0, A0 (Eqs.(6.112), (6.114),
|     |     |     | 1   | 3 4 5 | 6   |     |
| --- | --- | --- | --- | ----- | --- | --- |
(6.115),(6.116),(6.117))
| – themodifiedForemanparameters(cid:17)0,(cid:17)0,(cid:17)0 |     |     |     | (Eq.(6.42)) |     |     |
| ----------------------------------------------------------- | --- | --- | --- | ----------- | --- | --- |
z xz

| 218 |     |     |     |     |     | S.Birner |
| --- | --- | --- | --- | --- | --- | -------- |
– If the k(cid:3)p parameters are rescaled, also the Kane parameters E and
P1
E P2 (Eqs.(6.63),(6.64))areaffected,andconsequentlyalsotheKanemomen-
| tummatrixelementsP | andP | (Eqs.(6.81),(6.82)). |     |     |     |     |
| ------------------ | ---- | -------------------- | --- | --- | --- | --- |
1 2
Thezincblende8(cid:9)8k(cid:3)pHamiltoniancanbeparameterizedby
Summary.
thefollowing10quantities,
| (cid:129) thebandgapenergy | E atthe(cid:23) | point, |     |     |     |     |
| -------------------------- | --------------- | ------ | --- | --- | --- | --- |
gap
(cid:129) thespin-orbitsplit-offenergy (cid:6) ((cid:6) ,(cid:6) ,crystalfieldsplitting(cid:6) ),
|                                           |     | so  | 2 3  |       |     | 1   |
| ----------------------------------------- | --- | --- | ---- | ----- | --- | --- |
| (cid:129) theopticalmomentummatrixelement |     |     | E (E | ,E    | ),  |     |
|                                           |     |     | P    | P1 P2 |     |     |
(cid:129) theenergyoftheaverageofthethreevalencebandedges E v;av ,
| (cid:129) theconductionbandmassatthe |     | (cid:23) pointm | (m  | ,m  | ),  |     |
| ------------------------------------ | --- | --------------- | --- | --- | --- | --- |
|                                      |     |                 | e   | e;k | e;? |     |
(cid:129) theLuttingerparameters (cid:8) ,(cid:8) ,(cid:8) ,(cid:22) (A ,A ,A ,A ,A ,A ,A ),
|                                          | 1   | 2 3 | 1 2     | 3     | 4 5 6 7 |     |
| ---------------------------------------- | --- | --- | ------- | ----- | ------- | --- |
| (cid:129) theinversionasymmetryparameter |     |     | B (B ,B | ,B ), |         |     |
|                                          |     |     | 1       | 2 3   |         |     |
where the 19 wurtzite parameters are given in parenthesis if different from
thezincblendeones.Toaccountforstraineffects4additionalparametersare
requiredforzincblende,and7forwurtzite(see[30]fordetails),
(cid:129) thehydrostaticconductionbanddeformationpotential a(cid:23) (a(cid:23) ,a(cid:23) ),
|     |     |     |     |     | c c;k c;? |     |
| --- | --- | --- | --- | --- | --------- | --- |
(cid:129) thevalencebanddeformationpotentials a ,b,d (d ,d ,d ,d ,d ,d ).
|     |     |     | v;av |     | 1 2 3 4 | 5 6 |
| --- | --- | --- | ---- | --- | ------- | --- |
6.2 Applications
In this section results of k(cid:3)p calculations for bulk semiconductors are shown for
diamond,andforunstrainedandstrainedInAs.Severalexamplesofk(cid:3)pcalculations
for heterostructures are presented. They cover spurious solutions, a spherical
quantumdot and heterostructuresshowing the untypicaltype-IIand type-IIIband
alignments.Finally,self-consistentk(cid:3)pcalculationsofatwo-dimensionalholegas
indiamondfordifferentsubstrateorientationsareanalyzed.Whereverpossible,the
k(cid:3)p results are comparedto tight-bindingcalculations.All these calculationshave
beenperformedusingthenextnanosoftware[8,43].
6.2.1 SpuriousSolutions
The numerical discretization of the single-band and k(cid:3)p Schrödinger equations
have been discussed in detail in [1,30]. Everybody that numerically implements
a k(cid:3)p Hamiltonian will sooner or later encounter ‘spurious solutions’. These are
unphysicalwavefunctionsthatlookstrange,e.g.iftheyoscillateverystronglyorif
theyhave spikes at materialinterfaces.Occasionally,their energiesare evenlying

6 TheMulti-Bandk(cid:3)pHamiltonianforHeterostructures:ParametersandApplications 219
withintheforbiddenbandgap.Thesesolutionsmightarisefromincorrectoperator
ordering,i.e. incorrectdiscretization, or from the used k(cid:3)p parameters. A detailed
discussiononspurioussolutionscanbefoundin[1].Vepreketal.[53]relatedthe
spurioussolutionproblemtothelossofellipticityofthedifferentialoperator.They
derivedacriteriathatmustbefulfilledbythek(cid:3)pparameterstoestablishellipticity.
Forallmaterialsusedinacalculation,thenextnanosoftwareautomaticallyoutputs
this information so that one can check if this criteria is fulfilled. Foreman [27]
suggestedtogetridofspurioussolutionsbysettingS D0(Eq.(6.62)).Thisrequires
| arescalingoftheE |     | parameter |     |     |     |     |
| ---------------- | --- | --------- | --- | --- | --- | --- |
P
|     |     |         | (cid:2) |            | (cid:3) |         |
| --- | --- | ------- | ------- | ---------- | ------- | ------- |
|     |     | (cid:5) | (cid:6) |            |         |         |
|     |     |         | m E E   | C(cid:6)   |         |         |
|     |     |         | 0 gap   | gap so     |         |         |
|     |     | E P D   |         |            | ;       | (6.158) |
|     |     |         | m E     | C 2(cid:6) |         |         |
|     |     |         | e gap   | 3 so       |         |         |
inordertostillgetthecorrectconductionbanddispersion.NowE isfittedtothe
P
electron mass m , rather than having S as the fitting parameter. Essentially this
e
impliesthatremote-bandcontributionscancelthefree-electronterm.Analternative
is to set S D 1 which corresponds to entirely neglecting remote bands. The
appropriateequationforE
P thenreads
|     |     |         | (cid:2)  |             | (cid:3) |         |
| --- | --- | ------- | -------- | ----------- | ------- | ------- |
|     |     | (cid:5) | (cid:6)  |             |         |         |
|     |     | m       | E        | E C(cid:6)  |         |         |
|     |     |         | 0 gap    | gap         | so      |         |
|     |     | E D     | (cid:5)1 |             | :       | (6.159) |
|     |     | P m     | E        | C 2 (cid:6) |         |         |
|     |     |         | e gap    | 3 so        |         |         |
Tobeconsistent,themodifiedDKK(Eqs.(6.101),(6.103),(6.105))orthemodified
Luttingerparameters(Eqs.(6.118),(6.119),(6.120),(6.121))havetoberecalculated
using the new value of E . Analogous equations for the wurtzite case can be
P
obtainedfromEqs.(6.63)and(6.64).
AccordingtoAndlauer[1],for.L0C1/S
|     |     |     | <   | 0nooscillatoryspurioussolutions |     |     |
| --- | --- | --- | --- | ------------------------------- | --- | --- |
exist. He discussed spurioussolutions for one-dimensionalstructures in [2]. Here
wegivethedetailsofasimpletwo-dimensionalexamplesothatanyoneinterested
in spurioussolutions can reproducethese results. A quadratic InAs quantumwire
ofdimensions5(cid:9)5 nmissurroundedbyaGaAsbarrierof10 nmthickness.The
k(cid:3)p parameters (without rescaling) for InAs are (cid:8) 1 D 20:0, (cid:8) 2 D 8:5, (cid:8) 3 D 9:2,
m D 0:026m , (cid:6) D 0:39 eV, E D 0:417 eV, E D 28:8 eV and the ones
| e   | 0 so |     | gap |     | P   |     |
| --- | ---- | --- | --- | --- | --- | --- |
forGaAsare(cid:8) D 6:98,(cid:8) D 2:06,(cid:8) D 2:93,m D 0:067m ,(cid:6) D 0:341 eV,
|     | 1   | 2   | 3   | e   | 0 so |     |
| --- | --- | --- | --- | --- | ---- | --- |
E D 1:519 eV,E D 21:5 eV.Theactualparametersthatwereusedhavebeen
| gap |     | P   |     |     |     |     |
| --- | --- | --- | --- | --- | --- | --- |
rescaledsothatS D1(Eq.(6.159))followingthesuggestionsdescribedabove.For
thevalencebandoffsetbetweenInAsandGaAswetookEVBO
|     |     |     |     |     | D 0:044 | eV.This |
| --- | --- | --- | --- | --- | ------- | ------- |
v;av
is the offset with respect to the average energy of all three hole band edges. The
dimension N of the 8(cid:9) 8 k(cid:3)p Hamiltonian matrix is N D 6;728 corresponding
to a total of 29(cid:9)29 grid points with a grid spacing of 1:0 nm in each direction.
Figure6.2showstheprobabilitydensity 2.x;y/ofthegroundstateofthissquare
1
InAs nanowire. While the 2D plot looks kind of okay, the horizontaland vertical
slicesthroughthecenterrevealsomekinksinthedensitywhichshouldnotbethere.
The energies of the ground state at E D 0:138 eV (twofold degenerate) and of
1

| 220 |             |             |                  | S.Birner |
| --- | ----------- | ----------- | ---------------- | -------- |
|     | psi_squared | derauqs_isp | horizontal slice |          |
0.02
10
0.01
|       |     |             | –10 0          | 10 (x) |
| ----- | --- | ----------- | -------------- | ------ |
| )y( 0 |     | derauqs_isp | vertical slice |        |
0.02
0.01
–10
| –10 | 0   | 10  | –10 0 | 10  |
| --- | --- | --- | ----- | --- |
|     | (x) |     |       | (y) |
Fig.6.2 Probabilitydensity 2.x;y/ofthegroundstateofasquareInAsnanowire.Alsoshown
1
arehorizontalandverticalslicesthroughthecenter
psi_squared
|     |     | derauqs_isp | horizontal slice |     |
| --- | --- | ----------- | ---------------- | --- |
0.05
0.04
10
0.03
0.02
0.01
|       |     |             | –10 0          | 10 (x) |
| ----- | --- | ----------- | -------------- | ------ |
| )y( 0 |     | derauqs_isp | vertical slice |        |
0.05
0.04
0.03
0.02
–10
0.01
| –10 | 0    | 10  |       |        |
| --- | ---- | --- | ----- | ------ |
|     | ( x) |     | –10 0 | 10 (y) |
Fig.6.3 Probabilitydensity  2.x;y/ofthefirst excited stateofasquare InAs nanowire. This
2
spurioussolutionshowsaverypronouncedoscillatorybehavior.Theblacksquaresindicatezero
probabilitydensity
the excited state at E D 0:220 eV (fourfolddegenerate)are within a reasonable
2
range. Figure 6.3 shows the probability density  2.x;y/ of the first excited state
2
of this square InAs nanowire. This spurious solution is oscillating very strongly
whichcaneasilybeseen.Theblacksquaresinthe2Dplotindicatezeroprobability
density.

6 TheMulti-Bandk(cid:3)pHamiltonianforHeterostructures:ParametersandApplications 221
It is very challenging to develop a self-consistent k(cid:3)p Schrödinger–Poisson–
currentsolverthatwillautomaticallydetectspurioussolutionsiftheeigenenergies
arewithinareasonablerange(i.e.notwithinthebandgap)andifrelevantstatesthat
contributetothedensity(e.g.thegroundstateinourexample)showa‘reasonable’
probability density, especially if the band edge profile is complicated due to
alloy profiles, doping profiles, strain or piezoelectric fields. Rather than having a
convenient‘black-boxtool’,the user must alwayscheck if the wave functionsare
reasonable. There are also situations possible where the probability density looks
perfectly okay but the wave function itself is spurious [22]. In this case one is
probablynotabletorecognizethespurioussolutionbylookingatthedensity,band
edgeprofileorenergylevels.However,quantitiesthatdependonthecorrectnessof
thewavefunctions,likematrixelementsorcalculatedopticalabsorptionspectrawill
likely showstrange results. Itis challengingto detectthis. Recentprogressonthe
topicofspurioussolutionshasbeenmadebyEissfellerandVogl.Theydeveloped
aspurious-solution-freereal-spacemulti-bandenvelopefunctionapproachthatthey
termed‘symmetryadaptedfiniteelementmethod’(SAFE)[23].
6.2.2 Spin-OrbitCouplingin SiliconQuantumDots
It is difficult to compare numerical results of a three-dimensionalk(cid:3)p calculation
to analytical results due to its complexity. Thus one needs simple model systems
whereonecancomparetheresultsofdifferentnumericalimplementationsagainst
eachother.Inthisexamplewedemonstratetheeffectofspin-orbitcouplingonthe
degeneracyof the eigenstatesof a sphericalsilicon quantumdot(QD) with a dia-
meterof5 nm.Wesolvethe6(cid:9)6k(cid:3)pSchrödingerequationfortheholeeigenstates
wherewesetthespin-orbitcouplingenergyeitherto(cid:6) D44 meVortozero.For
so
simplicitywe assume infinitebarriersat the QD boundarieswhichis a reasonable
approximationassiliconnanocrystalsaretypicallysurroundedbyaSiO shellwith
2
alargevalencebandoffsetaround5 eV. Thevalencebandedgeenergyinsidethe
QDhasbeensettobe0 eV.TheDKKparametersthathavebeenusedare
„2 „2 „2
LD(cid:5)6:8 ; M D(cid:5)4:43 ; N D(cid:5)8:61 ; (6.160)
2m 2m 2m
0 0 0
thatcorrespondtotheLuttingerparameters(cid:8) D 4:22,(cid:8) D 0:39and(cid:8) D 1:44.
1 2 3
Theyrepresenttheanisotropyoftheholedispersioninsiliconwhichisratherstrong.
Figure6.4showstheenergyspectrumofthesphericalSiQDwith(redsquares)
and without(blue squares) spin-orbitsplitting. Without splitting there is a sixfold
degeneracy of the ground state. Spin-orbit splitting reduces this degeneracy to
fourfold. In general, each state is twofold degenerate due to spin. Additional
geometricdegeneraciesariseduetothesphericalsymmetryoftheQD.According
toBurdov[11]onecancalculatethegroundstateenergyforthisparticularsystem
fromtheLandM parameterswithahighdegreeofaccuracyusing

222 S.Birner
0.0
-0.1
-0.2 6
6
| )Ve( ygrene 4 | 4   |     |     |
| ------------- | --- | --- | --- |
| -0.3 2 4      |     |     |     |
2 6
4 6
4
| -0.4 | 2 2 |     |     |
| ---- | --- | --- | --- |
4 2
|     | 2   | 6 4 |     |
| --- | --- | --- | --- |
-0.5
4 2 6 4
4
D 4 4 2
| -0.6 = 0 eV |     |     | 6 4 |
| ----------- | --- | --- | --- |
so
| D = 0.044 eV |     | 2   | 4   |
| ------------ | --- | --- | --- |
so 22
-0.7
| 0 10 | 20 30 | 40 50 | 60  |
| ---- | ----- | ----- | --- |
eigenstate number
Fig.6.4 Hole energy levels of a spherical silicon quantum dot of diameter 5nm with (blue
squares) and without (red squares) spin-orbit coupling calculated with the k(cid:3)p method. The
degeneraciesofthelevelsareindicatedbynumbers
„2 (cid:4)2
| E D(cid:5) |     |     | (6.161) |
| ---------- | --- | --- | ------- |
1 2m R2
h
| 3m              |     | 3m          |           |
| --------------- | --- | ----------- | --------- |
|                 | 0   | 0           |           |
| m h D           |     | D           | ; (6.162) |
| .2m0LC1/C2.2m0M | C1/ | 2m0.LC2M/C3 |           |
| „2              | „2  | „2          |           |
where R is the radius of the sphere and m D (cid:5)0:237m is the isotropic hole
|     | h   | 0   |     |
| --- | --- | --- | --- |
massforourchoiceofparameterswiththeminussignfortheholemassindicating
that the dispersion in the bulk material is bent downwards. The calculated value
for the ground state energy E D (cid:5)0:254 eV is close to our numerical value of
1
(cid:5)0:237 eV using the 6(cid:9)6 k(cid:3)p method. Burdov writes down Eq.(6.162) without
thefreeelectronterm‘C1’whichisoverallconsistentwithintheirarticlebuttheir
parameters [11] are unfortunately incorrect. The parameters given in Eq.(6.160)
whicharederivedfromtheLuttingerparametersofLawaetz[34]arethecorrectones
whereasthe parameterstermed L and M in Burdov’sarticle are actually the LLK
andMLK
parameters(Eqs.(6.33),(6.34)).Thustheyhavetobecorrectedby‘C1’,
i.e. LLK D (cid:5)5:8 „2 and MLK D (cid:5)4:43 „2 would have been the correct values
| 2m0 | 2m0 |     |     |
| --- | --- | --- | --- |
to be consistent within their article (see also the discussion on the different and
thusconfusingdefinitionsof theL andM parametersin Sect.6.1).Consequently,
their calculated hole mass of m D (cid:5)0:19m has to be corrected by our value of
h 0
m D(cid:5)0:237m .
h 0
Forcomparison,theresultsofthesingle-bandcalculationswithisotropicheavy,
light and split-off hole masses are shown in Fig.6.5 for the same quantum dot.
Here, each state is twofold degenerate due to spin but only one of these two
energy levels is shown. The numbering of the horizontal axis, however, is taking

6 TheMulti-Bandk(cid:3)pHamiltonianforHeterostructures:ParametersandApplications 223
0.0
1s
m = 0.237 m
hh 0
2p m = 0.153 m
-0.5 lh 0
3d m = 0.234 m
so 0
2s
-1.0
4f
3p
-1.5 3s 4d
4p
-2.0
-2.5
-3.0
0 20 40 60
eigenstate number
Fig.6.5 Holeenergylevelsofasphericalsiliconquantumdot(‘artificialatom’)ofdiameter5nm
for heavy (black squares), light(red squares) and split-off holes (blue squares) calculated with
thesingle-bandSchrödingerequation.Thedegeneraciesofthelevelsareindicatedbythestandard
atomicorbitalnotationknownfromtheelectronconfigurationofatoms
spin into account. Figure 6.4 shows the lowest 60 eigenvalues. This numbering
corresponds roughly to the first 20 eigenvalues for each hole species in Fig.6.5.
Thedegeneraciesofthelevelsareindicatedbythestandardatomicorbitalnotation
known from the electron configuration of atoms (1s, 2p, 3d, 2s, 4f, :::). From
that labeling it becomes clear why quantum dots are termed ‘artificial atoms’. In
contrast to real atoms, their energy levels can be tuned to match technologically
relevant energy regimes, while showing qualitatively similar energy spectra as
atoms,atleastforsphericaldots.Self-organizedquantumdots,however,aremainly
showing an energy spectrum similar to a two-dimensional harmonic oscillator as
their confinementpotentialin the plane perpendicularto the growth direction can
often be approximated by a parabolic confinement. The fivefold degeneracy of
the d levels and the sevenfold degeneracy of the f level is not reproduced well
because the ideal shape of the sphericalQD is approximatedby a QD discretized
onarectangulargridhavingcubicsymmetry.Obviously,thenumericalsingle-band
results are very poor in comparison to the k(cid:3)p results with the exception of the
groundstateenergyE D(cid:5)0:265 eV.
1
Forthisparticularsphericalgeometry,theeigenvaluesarehighlydegenerate,not
only due to spin but also due to geometry. This sometimes causes problems for
certaineigenvaluesolversastheymightmisssomeofthesedegenerateeigenvalues.
For instance, our implementation of the Arnoldi method that uses Chebyshev
polynomials as preconditioner [51] missed some degenerate eigenvalues. For this
reason it is of greatadvantageif any numericalsoftware has redundancyin terms
of several eigensolvers, where one can choose from, in order to check results

224 S.Birner
for consistency and accuracy, as well as performance. The ARPACK eigenvalue
solver[35]tookaround6minfor60eigenvectorswherethedimensionofthematrix
wasN D 55;566correspondingto 21(cid:9)21(cid:9)21 D 9;261gridpointswith a grid
resolutionof0:25 nmineachdirection.
6.2.3 Type-III Broken-Gap BandAlignment:HgTe–CdTe
QuantumWell
HgTe is an interesting material for studies of the intrinsic spin Hall effect [10]
and the quantum spin hall effect [6], or spin splitting effects in general due to its
large Rashba-type spin-orbitsplitting. HgTe is a zero-gapsemiconductorthat can
be embedded between CdTe layers to form a HgTe–CdTe quantum well (QW)
heterostructure which shows an interesting type-III band alignment where the
valencebandedgeintheHgTeQWliesaboveitsconductionbandedge.Duetothis
band alignment it is not possible to apply a single-band Hamiltonian. Thus a k(cid:3)p
ortight-bindingapproachisrequired.LargeHgTequantumwellshaveaninverted
band structure where the highest hole state (h ) lies above the lowest electron
1
state (e ). For smaller quantum well widths, the quantum confinement increases
1
andbelowacriticalwellwidth,thebandstructurebecomesnormalagainwiththe
electron state above the hole state. Figure 6.6 shows the square of the calculated
k(cid:3)p wave functionsof e and h at the crossoverwell width at 6:5 nm. Increasing
1 1
thewellwidthshiftsthee statebelowtheh state.ThisisshowninFig.6.7where
1 1
theprobabilitydensityoftherelevantstateshavebeencalculatedwiththeempirical
tight-binding method for a 7:8 nm HgTe quantum well. One can nicely see that
in thetight-bindingmethodtheenvelopeofthe probabilitydensity correspondsto
k(cid:3)penvelopefunctions.Forthesp3d5s(cid:4) tight-binding[33]calculations,weuseda
valence band offsetof 0:4 eV. For thek(cid:3)p calculations, we took exactly the same
materialparametersasin [44], includingtheirvalencebandoffsetof0:570 eV.In
bothcases,weneglectedstraineffectsforsimplicity.
Figure 6.8 shows the energies of the electron and hole states in a HgTe–CdTe
quantum well as a function of HgTe QW width calculated with the 8 (cid:9) 8 k(cid:3)p
method.Thecrossoverofnormalto invertedbandstructureoccursaround6:5 nm
andcorrespondstothesituationinFig.6.6.Thedashedlinesindicatetheenergetic
positionsoftheconductionandvalencebandedgesoftheHgTeQW.Ourresultsfor
thecrossoverwidthareingoodagreementtothecalculationsofNoviketal. [44],
andalsoclosetotight-bindingcalculations(notshown).
The nextnano software package allows to perform systematic comparisons
betweenthek(cid:3)pandthetight-bindingmethodforquantumwells.

6 TheMulti-Bandk(cid:3)pHamiltonianforHeterostructures:ParametersandApplications 225
1.5
CdTe HgTe CdTe
1.0
0.5
0.0
-0.5
-1.0
-10 -5 0 5 10 15
)Ve(
ygrene e 1 h 1
position (nm)
Fig.6.6 Probability density of the lowest electron .e / and highest hole .h / eigenstates of a
1 1
6:5nm HgTequantum wellcalculated withthek(cid:3)pmethod. In thek(cid:3)pmethod, theeigenstates
correspondtoenvelopefunctions.Theconduction(blacksolidline)andvalencebandedges(red
solidline)formatype-IIIbandalignment
3.0
CdTe HgTe CdTe
2.5
2.0
1.5
1.0
0 20 40 60 80 100
)Ve(
ygrene
h
e 1
1
no. of atomic layer
Fig.6.7 Probability density of the lowest electron .e / and highest hole .h / eigenstates of a
1 1
7:8nmHgTequantumwellcalculatedwiththeempiricaltight-bindingmethod
6.2.4 Type-II Broken-Gap Band Alignment:InAs–GaSb
Superlattice
Type-IIbrokengapheterostructureshavetheunusualpropertythatinonematerial
the lowestconductionbandedge energylies below the highestvalence bandedge
energy of the material next to it. Consequently, they cannot be modeled by a

226 S.Birner
0.5
e
e 3
0.4 2
0.3
0.2
0.1
0.0 h
1
h e
-0.1 1 1
-0.2 h
2
h HgTe (cb)
-0.3 3
2 3 4 5 6 7 8 9 10
)Ve(
slevel
ygrene
e
1 crossover of e andh 1 1
at ~6.5 nm
HgTe (vb)
HgTe QW width (nm)
Fig.6.8 Calculated energies of the electron and hole states in a HgTe–CdTe quantum well as
afunction of HgTe QWwidth(8(cid:7)8k(cid:3)p). Thecrossover ofnormal toinverted band structure
occursaround6:5nmandcorresponds tothesituationinFig.6.6.Thedashedlinesindicatethe
conductionandvalencebandedgesoftheHgTeQW
single-bandmodel,similarasthetype-IIIstructuresoftheprevioussection.There
will be a strong coupling of the electron and hole wave functions, in some cases
evenaverystrongwavefunctionhybridization,makingiteventuallyimpossibleto
distinguish between electron and hole states if the lowest ‘conduction’band state
liesbelowthe highest‘valence’bandstate [3,29,57]. Inthissection,we calculate
the energy dispersion of an InAs–GaSb superlattice along the in-plane directions
k andalongthesuperlatticedirectionk bytwodifferentmethods,the8(cid:9)8k(cid:3)p
k SL
andthesp3d5s(cid:4)[33]tight-bindingmethod.Suchstructuresarerelevantforinfrared
detectorsor to study semimetal–semiconductorphase transitions.Remarkably,for
certain layer widths the in-plane subband dispersion becomes linear, indicating
vanishing effective masses [3]. In such a situation, the band structure of the
InAs–GaSb superlattice is similar to the band structure around the Dirac point in
graphene, where a two-dimensional gas of massless Dirac fermions is formed. It
isinterestingtonoticethatsuchpropertiescanalsobeachievedbygrowingInAs–
GaSbsuperlattices.However,suchtopicsarenotpartofourstudyhere.
First, we examine the bulk band structure of InAs along the [110] and [100]
directions in k space at zero temperature. We compare our 8 (cid:9) 8 k(cid:3)p model to
the single-band effective mass dispersions and to the more sophisticated sp3d5s(cid:4)
tight-binding model which allows one to calculate the bulk band structure in the
whole Brillouin zone accurately also for higher-lying conduction bands, e.g. the
oneswith minima atthe X pointsin the Brillouinzone.Thelatter is also possible
fora k(cid:3)p modelwhere more thaneightbandsare included[50]. Figure6.9 shows
theresults.Theparabolicmodel(dottedlines)isreasonableonlyforsmallkvectors
aroundthe (cid:23) point.We used effectivemasses of m D 0:023m , m D 0:41m ,
e 0 hh 0
m D0:026m andm D0:14m fortheelectron,heavyhole,lightholeandsplit-
lh 0 hh 0
offhole,respectively.Theenergiesforthe bandgapE D 0:417 eV andforthe
gap

6 TheMulti-Bandk(cid:3)pHamiltonianforHeterostructures:ParametersandApplications 227
1.5
1.0
0.5
E
gap
0.0
-0.5
-1.0
-0.2 -0.1 0.0 0.1 0.2
k110(Angstrom-1) k100(Angstrom-1)
)Ve(
ygrene
single-band
8x8 k.p
tight-binding
D
so
Fig.6.9 EnergydispersionofbulkInAsalongthe[110]and[100]directionsinkspacecalculated
with the parabolic model (dotted lines), the 8(cid:7)8 k(cid:3)p model (black solid lines) and with the
sp3d5s(cid:3)tight-bindingparameterization(reddashedlines)atT D0K.Alongthe[100]direction
theenergiesaretwofolddegeneratewhilethisspindegeneracyisliftedalongthe[110]direction
forboththek(cid:3)pandthetight-bindingmodel
split-offenergy(cid:6) D 0:38 eV,whichareobtainedfromexperiment,arethesame
so
inallmodelsandareindicatedbythearrows.Fortheparabolicandthek(cid:3)pmodel,
these values are input parameters while the tight-binding parameters are fitted to
yield these values. InAs is a material where the band gap and the split-off energy
areofsimilar energy.Thisistypicallynotthe case forthe groupIV ormostother
III–Vmaterials.Alongthe[100]directiontheenergiesaretwofolddegenerateinall
models. Due to symmetry arguments, also along the [111] directions the energies
are twofold spin degenerate (not shown). However, this spin degeneracy is lifted
alongthe [110]directionfor boththe k(cid:3)p (black solid lines) andthe tight-binding
model(reddashedlines).Forboth,intersubbandtransitionsinInAsquantumwells
anddensitycalculations,wherethecarriersarelocatedmainlyaroundtheGamma
point,onlysmallkvaluesarerelevant.Forsmallkvalues,thek(cid:3)penergydispersion
isreasonablyclosetothetight-bindingdispersionforbothdirections,alsointerms
of spin-splitting. In this calculation, the k(cid:3)p inversion asymmetry parameter B
(Eq.(6.67))wastakentobenonzero(B D 3:60
„2
[15]).Ifitwerezero,whichis
2m0
thetypicalassumptioninpracticallyall k(cid:3)pcalculations,aspin-splittingalongthe
[110]directionwouldnotbeobtained.Weconcludethatthek(cid:3)pmodelissufficiently
accurateasadescriptionoftherealisticbandstructure.Ofcourse,thetight-binding
approachisalso a modelbutit hasbeenfitted to energiesand massesthroughthe
entireBrillouinzone,soonecanassumethatitisaveryreasonablemodel.
We now examine the bulk band structure of biaxially, tensilely strained InAs
with respect to a GaSb substrate. The biaxial strain " D 0:0062 is with respect
k
to the .x;y/ plane (which we call in-plane) and the strain " D (cid:5)0:0067 is
?
with respect to the z direction (which we call out-of-planedirection). Figure6.10

228 S.Birner
1.5
1.0
0.5
E
gap
0.0
-0.5
-1.0
-0.2 -0.1 0.0 0.1 0.2
k110(Angstrom-1) k100(Angstrom-1)
)Ve(
ygrene
single-band
8x8 k.p
tight-binding
Fig.6.10 Energy dispersion of biaxially, tensilely strained InAs along the [110] and [100]
directions(in-planedirections)calculatedwiththeparabolicmodel(dottedlines),the8(cid:7)8k(cid:3)p
model(blacksolidlines)andwiththesp3d5s(cid:3)tight-bindingparameterization(reddashedlines)
atT D0K.Alongthe[100]directiontheenergiesarestilltwofolddegenerateforthek(cid:3)pmodel
whilethisspindegeneracyisliftedforthetight-bindingmodel
shows the energy dispersion of biaxially, tensilely strained InAs along the [110]
and [100] directions(in-planedirections) in k space calculated with the parabolic
model(dottedlines),the8(cid:9)8k(cid:3)pmodel(blacksolidlines)andwiththesp3d5s(cid:4)
tight-binding parameterization (red dashed lines) at T D 0 K. Along the [100]
directiontheenergiesarestilltwofolddegenerateforthek(cid:3)pmodel,whilethisspin
degeneracyisnowliftedforthetight-bindingmodel.Thesingle-bandresultshave
thesamemassesasforunstrainedInAsbutthebandedgesareshiftedinthesame
wayasforthek(cid:3)pmodel.Theenergiesofthesebandedgescaneasilybeobtained
bydiagonalizingthebulkk(cid:3)pHamiltonian,thatincludesthedeformationpotentials
andstrain [30], atk D 0.Alternatively,forgrowthalonganydirection,analytical
equations can be used instead to obtain the shifted and split band edges due to
strainforthesingle-bandmodel[52].Thecommonzeropointofenergyforallthree
modelshasbeen set to the highesthole energylevel. The bandgap hasdecreased
toE D0:359 eVbecausetheunitcellhasincreased,correspondingtoapositive
gap
hydrostatic strain of " D 0:0057. (If the unit cell increases due to increasing
hydro
temperature,thebandgapalsogetssmaller.)Thedegeneracyoftheheavyandlight
holebandedgesatthe(cid:23) pointisnowliftedandtheyareseparatedby0:049 eV.
Figure 6.11 shows the same as Fig.6.10 but along the [001] (out-of-plane)
and [100] (in-plane) directions. Along both directions the energies are twofold
degenerate for the k(cid:3)p model, while this spin degeneracy is lifted for the tight-
binding model. Along the [001] (out-of-plane) direction the dispersion is now
very different. The heavy and light hole dispersions cross along the out-of-plane
direction.Nowthehighestholebandis‘light’alongtheout-of-planedirection,and
‘heavy’alongthein-planedirections.Thefirstexcitedholestateishowever‘heavy’

6 TheMulti-Bandk(cid:3)pHamiltonianforHeterostructures:ParametersandApplications 229
1.5
1.0
0.5
E
gap
0.0
-0.5
-1.0
-0.2 -0.1 0.0 0.1 0.2
k001(Angstrom-1) k100(Angstrom-1)
)Ve(
ygrene
single-band
8x8 k.p
tight-binding
Fig.6.11 Energydispersionalongthe[001](out-of-plane)and[100](in-plane)directionsforthe
samesituationasinFig.6.10.Alongthe[001](out-of-plane)directionthedispersionisnowvery
different. Both, thek(cid:3)p(black solidlines)and thetight-bindingmodel (red dashed lines)show
verysimilarresultsalthoughthedispersionisnowrathercomplicated
alongtheout-of-planedirection,and‘light’alongthein-planedirections.Both,the
k(cid:3)pandthetight-bindingmodelshowverysimilarresultsalthoughthedispersionis
nowrathercomplicated.Thisgivesfurtherconfidenceintoourk(cid:3)pmodel.
Thenextnanosoftwarepackageallowstocalculatethek(cid:3)pandthetight-binding
bulk band structure for unstrained or biaxially strained zinc blende materials, and
alsoforternaryalloys,makingitveryconvenienttoperformsystematiccomparisons
betweenthebulkk(cid:3)pandthetight-bindingmethod.
Now we turn to the InAs–GaSb heterostructure. Our structure consists of a
3:7 nm (24 atomic layers) GaSb and a 6:7 nm (44 atomic layers) InAs region.
Similarstructureshavebeeninvestigatedtheoreticallywiththek(cid:3)pmethodbye.g.
Grein et al. [29] or Zakharova et al. [57]. Periodic boundary conditions are used
to mimic a superlattice with a periodic length of L D 10:4 nm correspondingto
k D (cid:4)=L D 0:30 nm(cid:5)1. Strain has been included assuming that the GaSb
SL;max
layer is unstrained and that the InAs layer is biaxially strained with respect to a
GaSbsubstratewith" D0:0062and" D(cid:5)0:0067,i.e.InAsistensilelystrained.
k ?
In order to avoid spurious solutions, the k(cid:3)p material parameters were rescaled
accordingtoEq.(6.159)sothatS D 1(seeSect.6.2.1).Theserescaledparameters
werealsousedinthepreviousfiguresforthebandstructureofbulkInAs.Thegrid
spacingresolutionwas0:1 nminthek(cid:3)pcalculation.Thetight-bindingcalculations
have been performed with the same method as in the previous section. For both
thebulkk(cid:3)pandthetight-bindingcalculation,theconductionandthethreevalence
bandedgeenergiesatk D 0areidentical.ThisholdsforstrainedInAs(Figs.6.10
and6.11)andforGaSb.However,itcannotbeavoidedthatslightdeviationsinthe
bulkdispersionoccurfornonzerokvectorsduetothedifferentmethodsemployed,

230 S.Birner
0.5
0.4
0.3
0.2
0.1
e 1
0.0
-0.1
-0.2
-0.3
-0.4
-0.03 -0.02 -0.01 0.00 0.01 0.02 0.03
k (Angstrom-1) k (Angstrom-1)
|| SL
)Ve(
ygrene
k 100
||
k 110
||
k 001
SL
h
1
Fig.6.12 Energy dispersion ofastrained InAs–GaSb superlattice alongthein-planedirections
inkspace,k100andk110,andalongthesuperlatticegrowthdirectionk calculatedwiththek(cid:3)p
k k SL
method.Forsmallkkvectorsthedispersionispracticallyisotropic
inparticularifstrainispresent.Consequently,itisexpectedthatforheterostructure
calculations,thek(cid:3)pandtight-bindingcalculationsdeviateevenmore.
Figure6.12showstheenergydispersionofthestrainedInAs–GaSbsuperlattice
along the in-plane directions in k space, k100 and k110, and along the superlattice
k k
growth direction k calculated with the 8(cid:9)8 k(cid:3)p method. For small k vectors
SL k
the dispersion is practically isotropic. The highest hole state h does not have
1
any curvature along the superlattice direction k . The reason is that the ground
SL
state hole wave function is strongly confined in the individual GaSb layers (not
shown) and does not couple to neighboring GaSb layers. All other states couple
to neighboring layers and thus form minibands. The corresponding tight-binding
resultsareshownforcomparisoninFig.6.13.Nowthedispersionalongk issplit
k
by strain and shows a slight anisotropy. The spin-splitting is due to the fact that
zincblendematerialsdonothaveinversionsymmetry.Thisiscalledbulkinversion
asymmetry(BIA).Furthermore,theinterfacesdonothaveacommonatom,suchas
the As anion in AlAs–GaAs heterostructures. The latter can have a mirror plane
if the number of arsenic layers is odd. Thus for our tight-binding calculations,
no mirror plane is present. This is called structural inversion asymmetry (SIA).
Consequently, both BIA and SIA were involved. The B parameter that is related
to the missing inversion symmetry in zinc blende materials was assumed to be
zero in the k(cid:3)p calculations of Fig.6.12. Structural asymmetry due to the atomic
arrangement of the interfaces cannot be taken into account by the k(cid:3)p method.
However,spin-splitting due to structuralasymmetryintroducedby e.g. an electric
fieldorbyaheterostructurethatdoesnothaveaninversioncenter,isautomatically
taken into account by the k(cid:3)p method. Within the k(cid:3)p model, our superlattice
structurehasamirrorplane,i.e.ourstructureissymmetric,thereforespin-splitting

6 TheMulti-Bandk(cid:3)pHamiltonianforHeterostructures:ParametersandApplications 231
0.5
0.4
|     | k 100 |     |     |     |     |
| --- | ----- | --- | --- | --- | --- |
0.3 ||
|     | k 110 |     |     |     |     |
| --- | ----- | --- | --- | --- | --- |
||
|     | 0.2 k | 001 |     |     |     |
| --- | ----- | --- | --- | --- | --- |
)Ve( ygrene SL
|     | 0.1 | e   |     |     |     |
| --- | --- | --- | --- | --- | --- |
1
0.0
|     | -0.1 | h   |     |     |     |
| --- | ---- | --- | --- | --- | --- |
1
-0.2
-0.3
-0.4
|     | -0.03 -0.02 | -0.01 0.00   | 0.01 0.02      | 0.03 |     |
| --- | ----------- | ------------ | -------------- | ---- | --- |
|     | k           | (Angstrom-1) | k (Angstrom-1) |      |     |
|     | ||          |              | SL             |      |     |
Fig.6.13 Sameas Fig.6.12but now showing theresults of thetight-binding calculations. The
dispersionalongkkissplitbystrainandshowsaslightanisotropy
cannotbeobtainedherebecauseSIAisabsent,andBIAwasignored.Boththetight-
bindingandthek(cid:3)pcalculationsshowqualitativelyverysimilarresults,apartfrom
the crossing of the second and third holes states along the superlattice direction.
Alsotheenergylevelslookverysimilar.Therearerarecasesintheliteraturewhere
the B parameter was actually set to a nonzero value. Typically it is said that it
canbe neglectedor thatthe parameteris notknown.Cartoixà [15] lists valuesfor
a few III–V materials. In Fig.6.14 we used his values of B D 13:1 „2 (GaSb)
2m0
and B D 3:60 „2 (InAs). The isotropic dispersion for small k vectors, that we
|     | 2m0 |     |     | k   |     |
| --- | --- | --- | --- | --- | --- |
had for B D 0, is now slightly lifted. Also the twofold spin-degeneracy along
thek directionsisnolongerpresent.Theorderofmagnitudeofthespin-splitting
k
is comparableto the tight-bindingresults. Finally, we show the energydispersion
of a strained InAs–GaSb superlattice along the in-plane directions k100 and k110
|     |     |     |     | k   | k   |
| --- | --- | --- | --- | --- | --- |
calculated with the k(cid:3)p method, where the inversion asymmetry parameter B is
zero (blacksolid lines), and where it is nonzero(red dottedlines) to highlightthe
differences(Fig.6.15).Inthelattercasethetwofoldspindegeneracyoftheenergy
isliftedduetothebulkinversionasymmetryparameterB
| levelsfornonzerok | k   |     |     |     | as  |
| ----------------- | --- | --- | --- | --- | --- |
discussed above.Thereforethe results are closer to the tight-bindingcalculations.
Weconcludethatitisimportanttouseanonzerovaluefortheinversionasymmetry
| parameterB inordertogetmorerealisticresults. |     |         |     |     |     |
| -------------------------------------------- | --- | ------- | --- | --- | --- |
| 6.2.5 ValenceBandStructureof                 |     | Diamond |     |     |     |
Intrinsic diamond is an insulator with an indirect band gap of 5:5 eV at room
temperature. In this section we discuss the valence band structure of diamond

232 S.Birner
0.5
0.4
| k 100 |     |     |     |
| ----- | --- | --- | --- |
0.3 ||
| k 110 |     |     |     |
| ----- | --- | --- | --- |
||
| )Ve( ygrene 0.2 k | 001 |     |     |
| ----------------- | --- | --- | --- |
SL
0.1
e
1
0.0
| -0.1 | h   |     |     |
| ---- | --- | --- | --- |
1
-0.2
-0.3
-0.4
| -0.03 -0.02 | -0.01 0.00   | 0.01 0.02    | 0.03 |
| ----------- | ------------ | ------------ | ---- |
|             | (Angstrom-1) | (Angstrom-1) |      |
| k           |              | k            |      |
| ||          |              | SL           |      |
Fig.6.14 Energy dispersion ofastrained InAs–GaSb superlattice alongthein-planedirections
inkspace,k100andk110,andalongthesuperlatticegrowthdirectionk calculatedwiththek(cid:3)p
| k k |     | SL  |     |
| --- | --- | --- | --- |
method,wheretheinversionasymmetryparameterBhasanonzerovalue.Theisotropicdispersion
forsmallkkvectorsisnowslightlylifted.Alsothetwofoldspin-degeneracyalongkkisnolonger
present
0.5
0.4
0.3 k,B = 0
||
k
0.2 ||
)Ve( ygrene
0.1
e
1
0.0
| -0.1 | h   |     |     |
| ---- | --- | --- | --- |
1
-0.2
-0.3
-0.4
| -0.03 -0.02      | -0.01 0.00 | 0.01 0.02        | 0.03 |
| ---------------- | ---------- | ---------------- | ---- |
| k100(Angstrom-1) |            | k110(Angstrom-1) |      |
| ||               |            | ||               |      |
Fig.6.15 Energy dispersion ofastrained InAs–GaSb superlattice alongthein-planedirections
k100 and k110 calculated with the k(cid:3)p method, where the inversion asymmetry parameter B is
k k
zero(blacksolidlines)andwhereitisnonzero(reddottedlines).Inthelattercase,thetwofold
spindegeneracyoftheenergylevelsfornonzerokkisliftedduetothebulkinversionasymmetry
parameterB
and compare the energy dispersion along several directions in k space. For the
k(cid:3)p energydispersionsa numberofdifferentsets of Luttingerparametersthatcan
be found in the literature will be tested against each other. Surprisingly, there is
still a substantial lack of information about the details of the band structure of

6 TheMulti-Bandk(cid:3)pHamiltonianforHeterostructures:ParametersandApplications 233
5
0
-5
-10
-0.10 -0.05 0.00 0.05
k11m(Angstrom-1) k100(Angstrom-1)
)Vem(
ygrene D
so
Kono1 110
Kono1 111
Kono2 110
Kono2 111
Eremets 110
Bashenov 110
Fig.6.16 ComparisonofdifferentsetsofLuttingerparameterswherethe6(cid:7)6k(cid:3)pvalenceband
energydispersionleadstoincorrectcurvatureoftheholebands.Negativexaxis:energydispersion
alongthe[110](m D 0,solidlines)and[111](m D 1,dottedlines)directions;positivexaxis:
energydispersionalongthe(100)direction(solidlines)
diamond.Itseemsthatthereisnotmuchknownontheprecisevaluesofthevalence
band masses in diamond. Willatzen et al. [55] collected eight different sets of
Luttingerparametersfromdifferentauthors.Furthercomparisonshavebeenmade
byGheeraertetal.[28]andReggianietal.[49].Sowehaveatleast13differentsets
ofLuttingerparameters.Onlytwoofthemaresimilar(theonesofSaslowetal.and
vanVetchenetal.),allothersdeviatemoreorlesssubstantially.Previousworkdid
notcomparethe resulting valence band structuresfor these parameters.We found
thatforactuallyfourofthesesetsofLuttingerparameterstheholedispersionbends
intotheoppositedirection(negativemass).Figure6.16showsourresults.Weonly
plottheenergydispersionalongthedirections[110](solidlines)and[111](dotted
lines)(leftpartofthefigure)wherethesetsofparametersleadtoincorrectcurvature
oftheholebands.Thedispersionalong[100]isplottedinallcases(rightpartofthe
figure, solid lines). In diamond the split-off energy is very small ((cid:6) D 6 meV)
so
and indicated by the arrow. As we discard these sets of Luttinger parameters in
the following, we do not list the actual Luttinger parametersand their references.
Instead we refer to Table IV in [55] and references therein. The parameters by
Eremets et al. (black solid lines) and Bashenov et al. (red solid lines) lead to a
dispersion along the [110] direction where the curvature is almost flat and has
negative slope at jkj > 0:035 Å(cid:5)1 (Eremets) or at jkj > 0:016 Å(cid:5)1 (Bashenov).
Thisfactwasalreadydiscussed byBashenov.Konoetal. have publishedtwo sets
ofparameters.Forboththefirstset(bluelines)andthesecondset(greenlines),the
dispersionoftheuppermostholestatehasnegativeslopealongallthreedirections
[100], [110] and [111]. Furthermore, the second set (green dotted line) leads to
negativeslopeforvaluesofjkj>0:025 Å(cid:5)1 alongthe[111]direction.Thismakes
us believe that not all authors actually calculated the band structure for their set

234 S.Birner
0
-20
-40
-60
-80
-100
-0.10 -0.05 0.00 0.05 0.10
k110(Angstrom-1) k100(Angstrom-1)
)Vem(
ygrene
D
so
Rauch
Willatzen
Bagguley
Lawaetz
Fig.6.17 6(cid:7)6 k(cid:3)p valence band energy dispersion along the [110] and [100] directions for
differentsetsofLuttingerparameters
ofLuttingerparameters.Luttingerparametersareusuallydeterminedbycyclotron
resonanceexperiments.ThiswasthemethodemployedbyRauch[47]whoderived
an effective light hole mass of m D 0:70m that showed little anisotropy and a
lh 0
split-offholemassofm D1:06m withnoanisotropy.Healsoderivedavaluefor
so 0
theheavyholemassofm D 2:18m [48].We usedthesevaluesinourprevious
hh 0
work[18]whereweemployedasingle-bandmodel.We notethattheA,B andC
parametersoftheearlyworkofRaucharesignificantlydifferenttoallothersetsof
Luttingerparameters,andthereseemstobeevendoubtonthecorrectinterpretation
ofhisexperiment[28].
Figures6.17and6.18showthedispersionalong[110]and[111],respectively,as
well as along [100]for othersets of Luttingerparameters.We did not includethe
sets publishedby van Haeringenet al., Reggianiet al., Saslow et al., van Vetchen
etal.andHall.Thepurposeofthefiguresistodemonstratethatthereissignificant
varianceamongthoseparameters,andthattheenergydispersionoftheheavyhole
fortheRauchparameterscorrespondstoamuchlarger,i.e.heavierholemassthan
forothersetsofLuttingerparameters.
As there is currently no consensus about any experimentally derived set of
Luttinger parameters, we also investigated the band structure obtained from the
sp3d5s(cid:4) tight-binding(TB) parameterizationof Jancu et al. [33]. They published
empirical TB parameters for diamond. However, this set does not lead to a spin-
orbit splitting at k D 0 and thus all three hole bands are degenerate at the (cid:23)
point.Thereasonforthisisthattheysettheir(cid:6)=3parametertozero.Weadjusted
this parameter to (cid:6)=3 D 0:0024 eV so that we now obtain a split-off energy of
(cid:6) D 0:006 meV. This change is negligible with respect to the overall band
so
structure so that we can still use the original Jancu parameterization for all other
parameters.Onlythevalencebandstructureatthe(cid:23) pointisaffectedbyourchoice
of (cid:6)=3. We compared the k(cid:3)p dispersions for all sets of Luttinger parameters to

6 TheMulti-Bandk(cid:3)pHamiltonianforHeterostructures:ParametersandApplications 235
0
-25
-50
-75
-100
-0.10 -0.05 0.00 0.05 0.10
k111(Angstrom-1) k100(Angstrom-1)
)Vem(
ygrene
D
so
Rauch
Willatzen
Bagguley
Lawaetz
Fig.6.18 SameasFig.6.17butalongthe[111]and[100]directions
0
-5
-10
-15
-20
-25
-0.05 0.00 0.05
k11m(Angstrom-1) k100(Angstrom-1)
)Vem(
ygrene
D
so
100, TB
110, TB
111, TB
100, Willatzen
110, Willatzen
111, Willatzen
Fig.6.19 Energy dispersion along the high symmetry directions [100] (black), [110] (green),
[111](red)inkspacecalculatedbythetight-binding(TB)method(solidlines).Forcomparison
theresultsobtainedbydiagonalizingthebulk6(cid:7)6k(cid:3)pHamiltonianforeachkvectorisshown
fortheLuttingerparametersofWillatzenetal.(dottedlines)
ourcalculated tight-bindingbandstructure(notshown).The Luttingerparameters
ofWillatzenetal.weretheonesthatwereclosesttotheTBvalencebandstructure
along all three high symmetry directionsas shown in Fig.6.19.This is the reason
whyweuseWillatzen’sparametersinthefollowingalthoughwedonotclaimthat
thisisthe‘best’choice.Theirparametershavebeenderivedwithintheframework
of density-functional theory (local density approximation, self-consistent scalar-
relativisticlinearmuffin-tin-orbitalmethod).HavingestablishedoursetofLuttinger
parameters we are now prepared to analyze diamond surfaces as a function of
substrateorientationinthenextsection.

236 S.Birner
6.2.6 Self-ConsistentCalculations:InfluenceofSubstrate
OrientationsontheDensityofa Two-Dimensional Hole
Gas inDiamond
In this section we analyze the properties of the two-dimensional hole gas in
surface conducting diamond as a function of substrate orientation. We are using
a 6 (cid:9) 6 k(cid:3)p Hamiltonian to describe the charge accumulation at the diamond
surface. This self-consistent k(cid:3)p formalism [30] includes nonparabolicity effects
and warping. Self-consistent solutions of the Schrödinger–Poisson equation for
hydrogen-terminateddiamond(surfaceconductingdiamond)havepreviouslybeen
performed by Edmonds et al. [20]. They considered a single-band model with
effectivemassesderivedfromtheLuttingerparametersofWillatzenetal. [55] for
diamond.Incontrasttothesingle-bandmodelwithparabolicandisotropicmasses,
thek(cid:3)pmodelallowsustocomparedifferentdiamondsubstrateorientations,namely
(100), (110) and (111) with respect to their sensitivity. However, an important
ingredientfor k(cid:3)p calculations are the Luttinger parametersthat describe the hole
masses. For diamond we discussed these parameters in the preceding section and
arenowpreparedtoinvestigatethedensityofatwo-dimensionalholegas(2DHG)
in diamond for different substrate orientations at room temperature. Our model
systemconsistsofdiamondwherethe2DHGisinducedbyaconstantsurfacecharge
density. In real samples the 2DHG is induced by the hydrogentermination of the
diamondsurface. This results in a negativeelectron affinity of about (cid:9) D (cid:5)1 eV
whichcausesp-typesurfaceconductivity(surfaceconductingdiamond).Wesolve
the 6(cid:9)6 k(cid:3)p Schrödinger–Poissonequationself-consistentlyfor (100),(110)and
(111) substrate orientations. As boundaryconditionswe used a negative interface
chargedensityof(cid:17) D(cid:5)5(cid:9)1013 cm(cid:5)2atthediamondsurfaceinordertoinducea
2DHG, and a flat band boundarycondition in the bulk diamond, i.e. zero electric
field far away from the interface. The doping concentration was assumed to be
n-type in the whole diamond (0:5 (cid:9) 1018 cm(cid:5)3, nitrogen with ionization energy
Eion D1:7 eV).
D
Figure 6.20 shows our results. It can be clearly seen that the (111) substrate
orientation(reddashedlines)hasahigherdensitythanthe(100)orientation(black
solidlines).Evenahigherdensityisobtainedforthe(110)orientation(bluedash-
dottedlines).Thecorresponding2DHGsheetdensitiesare(cid:17) D5:8(cid:9)1012 cm(cid:5)2,
110
(cid:17) D 4:5(cid:9)1012 cm(cid:5)2 and (cid:17) D 3:0(cid:9)1012 cm(cid:5)2, respectively.The different
111 100
resultsforeachorientationareduetotheanisotropyofthevalencebandstructure.It
canalsobeseenfromthesheetdensitiesthattheinterfacecharge(cid:17)isnotcompletely
canceled (screened) by the 2DHG sheet charge density. Thus there is additional
band bending further away from the 2DHG region and not a flat band. This also
reveals the difference between the capacitance of an ideal parallel plate capacitor
andthe‘quantumcapacitance’[39]ofatwo-dimensionalelectronorholegas.We
usedtheLuttingerparametersofWillatzenetal.,motivatedbythediscussionofthe
previoussection.TheparametersbyReggianietal.,Saslowetal.,vanHaeringenet
al.andvanVetchenetal.showahigheranisotropy(warping)intermsof[111]vs.

6 TheMulti-Bandk(cid:3)pHamiltonianforHeterostructures:ParametersandApplications 237
0.5
0.0
-0.5
-1.0
0 1 2 3 4 5 6 7 8
)Ve(
ygrene
)3-mc8101(ytisned
eloh
160
single-band
[110] k.p
[111] k.p
[100] k.p E 120
F
80
vb
40
0
position (nm)
Fig.6.20 Holedensitiesandvalencebandedges(vb)ofatwo-dimensionalholegasindiamond
forvarioussubstrateorientations((110)—bluedash-dottedlines,(111)—reddashedlines,(100)—
blacksolid lines). The single-band results are independent of substrate orientation (gray dotted
lines)becauseisotropicmassesareused.TheFermilevelE isindicatedbythegraydashedline
F
[100]directionsleadingtoaslightlylargerdifferencewithrespecttotherespective
densities in this example (not shown). For comparison we also show the single-
bandresults(graydottedlines) obtainedwith theparabolicandisotropiceffective
massesbyRauch(m D 2:18m ,m D 0:70m ,m D 1:06m )whereforeach
hh 0 lh 0 so 0
ofthe three valencebandedgesthe single-bandSchrödingerequationwassolved.
In this case the results are independent of substrate orientation. As these masses
are much heavier than the masses by Willatzen (see also Figs.6.17 and 6.18),the
densityislargerthanforthek(cid:3)pformalism.Infact,thesingle-banddensityisalmost
entirelyduetotheoccupationofthehighestheavyholegroundstate.Alsofork(cid:3)p
along[110]onlythegroundstatecontributestothedensity.Thisisconsistentasthe
massalong[110]ismuchheavierthanalongtheotherdirections(seeFig.6.19).For
[111] the groundstate and the first excited state contribute to the density because
theyhaveverysimilarenergies,whereasfor[100]thegroundstateandthefirsttwo
excitedstatescontributetothedensity.Thelattertwoexcitedstatesalsohavevery
similar energies. This can be seen in Fig.6.21 which shows the three uppermost
eigenstates(squareoftheprobabilityamplitudeshiftedbyitseigenenergy)foreach
substrate orientationatk D 0. Infactbecause ofspin the six highesteigenstates
k
are shown but the two spin states have the same energy and the same probability
densityatk D0.Onlyfor[110](bluedash-dottedlines)theenergyoftheground
k
state lies abovethe Fermienergy(graydashedline), comparealso with Fig.6.25.
Theprobabilitydensitiesoftheuppermostthreestateshaveonlyonemaximumfor
[100](blacksolidlines)and[111](reddashedlines)directions,i.e.theyarederived
from the ground states of the heavy, light and split-off hole but these are in fact
mixedstates. Onlyfor[100]at k D 0,thesecondstate isa pureheavyhole,and
k
for[111]thegroundstate is50%heavyand50%lightwith nocontributionfrom
split-offholeatk D 0.Allotherstatesshowninthisfigurearemixedstates. For
k

238 S.Birner
1.2
1.0
0.8
0.6
0.4
0.2
0.0
-0.2
0 1 2 3 4 5
)Ve(
ygrene
[110]
[111]
[100]
vb
position (nm)
Fig.6.21 Threeuppermosteigenstates(squareoftheprobabilityamplitudeshiftedbyitseigenen-
ergy)foreachorientationatkkD0,valencebandedgeenergies(vb)andFermilevel
[110] the second excited state has one node. For all orientations our calculations
indicate that states with one node are not occupied (not shown). For confinement
along [110] direction, the maximum of the probability density is much closer to
the surface. This will have influence on the capacitance of diamondbiosensorsas
the2DHGdensityisthenmoresensitivetopotentialchangesatthesurface.Inthe
figure it looks as if only the first two states are plotted for [100] and [111]but in
fact three states are plotted for each. The reason is that for [100] the two excited
states have almost the same energy (separated by 4 meV) and the same shape,
whereasfor[111]thegroundstateandthefirstexcitedstatehavealmostthesame
energy(alsoseparatedby4 meV)andthesameshape(seealsoFig.6.25wherethe
energiesare shownin moredetail). As the triangular-likeconfinementpotentialis
verystrong,the 2DHG is located withinthe first few nanometers.Thisjustifies to
usea smallquantumregionof10 nm(nonuniformgrid,151quantumgridpoints)
withDirichletboundaryconditions.Thek D .k ;k / spacehasbeendiscretized
k x y
on41(cid:9)41D1;681kpointswithamaximumvalueofk D0:18 Å(cid:5)1 alongthe
max
k andk directions.
x y
Figures 6.22, 6.23 and 6.24 show the k -resolved hole density distribution
k
p.k ;k / for (110), (111) and (100) oriented diamond, respectively. In these
x y
plots one can see the amount that each k point contributes to the density. The
k
k D .k ;k / space refers to the rotated coordinate system and thus the k and
k x y x
k directionaredifferentforeachorientation(seefigurecaptions).Inallcasesthe
y
growthdirectionismeanttobealongthezdirection.Thek -resolvedholedensity
k
distributionfor(100)orienteddiamondhastobesymmetricwithrespecttok and
x
k (Fig.6.24).Thek -resolvedholedensitydistributionfor(111)lookssymmetric
y k
with respectto k andk (Fig.6.23).A detailedanalysis of the energydispersion
x y
(see Fig.6.25) reveals that the dispersion along k is in fact very similar to the
x

6 TheMulti-Bandk(cid:3)pHamiltonianforHeterostructures:ParametersandApplications 239
1 1 . . 6 5 horizontal slice
1.4
1.3
1.2
1.1
1
0.9
0.8
0.7
0.6
0.5
0.4
0.3
0.2
0.1
1.6
1.5
1.4
1.3
1.2
1.1
1
0.9
0.8
0.7
0.6
0.5
0.4
0.3
0.2
0.1
D2ytisned_pk
D2ytisned_pk
kp_density2D
vertical slice
–0.1
)y(
0.1
–0.1 0 0.1
(x)
0
–0.1 0 0.1 –0.1 0 0.1
Fig.6.22 kk-resolvedholedensitydistributionp.k
x
;k
y
/for(110)orienteddiamond.Here,k
x
is
relatedtoŒ100(cid:10)andk toŒ011(cid:10)direction.Theconfinementdirectionisparallelto[011].Theright
y
partshowsthehorizontalandverticalslicethroughthecenter
kp_density2D horizontal slice D2ytisned_pk
D2ytisned_pk vertical slice
–0.1
)y(
1.2
1.1
1
0.9
0.8
0.7
0.6
0.1 0.5
0.4
0.3
0.2
0.1
–0.1 0 0.1
(x)
0 1.2
1.1
1
0.9
0.8
0.7
0.6
0.5
0.4
0.3
0.2
0.1
–0.1 0 0.1 –0.1 0 0.1
Fig.6.23 kk-resolvedholedensitydistributionp.k
x
;k
y
/for(111)orienteddiamond.Here,k
x
is
relatedtoŒ112(cid:10)andk toŒ110(cid:10)direction.Theconfinementdirectionisparallelto[111]
y
onealongk (red dottedlines),thusjustifyingto expectan almostsymmetrick -
y k
resolveddensity.Thisisnotthecasefor(110)orienteddiamond(Fig.6.22).Inthis
case the k -resolved hole density distribution is elongated along the k direction
k x
indicatingthatitismorefavorableto occupystatesalongk ratherthanalongk .
x y
Tounderstandthispreferenceitisnecessarytoanalyzetheenergydispersionofthe
occupiedstates. Figure 6.25 revealsthat the energydispersion of the groundstate
h (bluedash-dottedline)haslesscurvaturealongthek directionratherthanthe
1 x
k direction. Consequently, this favors the occupation of the states along the k
y x
directionforincreasingenergy.

240 S.Birner
horizontal slice D2ytisned_pk
D2ytisned_pk
kp_density2D
vertical slice
–0.1
)y(
0.6
0.5
0.4
0.1 0.3
0.2
0.1
–0.1 0 0.1
(x)
0 0.6
0.5
0.4
0.3
0.2
0.1
–0.1 ( 0 x) 0.1 –0.1 0 0.1 (y)
Fig.6.24 kk-resolvedholedensitydistributionp.k
x
;k
y
/for(100)orienteddiamondHere,k
x
is
relatedtoŒ100(cid:10)andk toŒ010(cid:10)direction.Theconfinementdirectionisparallelto[001]
y
50
25
0
h
1
-25
h
1 h
2
-50
h
2
-75 h 3
h
2
-100
h
3
-125
-0.10 -0.05 0.00 0.05 0.10
k (Angstrom-1) k (Angstrom-1)
y x
)Vem(
ygrene
h 110
1
111
100
E
F
Fig.6.25 Dispersion of the highest hole energy levels for (100), (110) and (111) oriented
diamond. Onlyfor (110) oriented diamond (blue dash-dotted lines) the ground state liesabove
theFermilevel.Thek andk directionsarewithrespect totherotatedcoordinate system and
x y
thus are different for each orientation. (100) oriented diamond (black solid lines) is symmetric
withrespect tok andk whereas(111)diamond(reddashedlines)showsaslightasymmetry.
x y
(110)diamondshowsaverypronouncedasymmetry
Finally,weshowthecalculatedenergydispersionsofthehighestholeeigenstates
for each substrate orientation in Fig.6.25. The energy scale is the same as for
Fig.6.21 which shows the eigenstates at k D .k ;k / D 0. Only for (110)
k x y
oriented diamond the ground state h lies above the Fermi level E . The hole
1 F
energydispersionfor(100)orienteddiamondis symmetricwith respecttok and
x
k whereasfor(111)diamondaslightasymmetryispresent.(110)diamondshows
y

6 TheMulti-Bandk(cid:3)pHamiltonianforHeterostructures:ParametersandApplications 241
a very pronouncedasymmetry as already discussed. Also the energies at k D 0
k
andtheircontributionstothe densityhavealreadybeendiscussedwhenanalyzing
thesquareoftheprobabilityamplitudes(Fig.6.21).Atk D0eachstateistwofold
k
spin degenerate. Thus we labeled the uppermost ‘three’ states with h , h and h
1 2 3
although there are actually six states. The spin-splitting at nonzero k is due to
k
structuralinversionasymmetry(SIA).Thetriangularconfinementpotentialinduces
SIA in contrast to bulk diamond which has a center of inversion, i.e. no bulk
inversionasymmetry(BIA)andnoSIA.Onlythespin-splittingofthestatesh and
1
h for(100)diamondisnoticeableinthisfigure,inallothercasesitcanhardlybe
2
recognized.
Our calculations reveal a lot of information in terms of energies, energy dis-
persions, spatial extension and character of wave functions for each k vector, as
k
well as information on subband densities or even k -resolved densities for each
k
substrate orientation. This information is useful in understanding and optimizing
devicedesigns,althoughwe emphasizethatreliablebandstructureparametersare
needed as input. Our analysis is extremely useful when transitions between these
hole subbands are involved, e.g. in optical absorption experiments, as different
orientations show a significantly different energy spectrum, e.g. due to selection
rules. However, for experiments where mainly the density is involved, e.g. in
capacitance–voltage measurements, only the total density is relevant. Thus the
contribution of the individual subband densities to the total density is somehow
irrelevant, i.e. the precise spectrum of the energy levels is not as importantas for
opticalabsorptionexperiments.Dependingontheorientationeitheroneorseveral
subbandsareoccupiedbutthisisnotvitalasheremerelythetotaldensityisrelevant.
Neglecting any additional surface effects like surface relaxation or surface
reconstruction,ourcalculationsdemonstratethata(110)samplehasahigher2DHG
sheet density than a (111) sample, and that the latter has a higher sheet density
thana(100)samplewithrespecttothesameboundarycondition(negativeinterface
charge). This is equivalent to saying that the change in 2DHG sheet density of a
(110) sample is larger with respect to potential changes at the surface than for a
(111) or for a (100) sample, i.e. a (110) sample is more sensitive than (111) and
(100)samples,andconsequentlybettersuitedforsensordevices.
References
1.T. Andlauer, Discretization of multiband-k(cid:3)p-Schrödinger equations for multidimensional
semiconductornanostructures,Masterthesis,WalterSchottkyInstitutandPhysicsDepartment,
TechnischeUniversitätMünchen(2004)
2.T. Andlauer, Optoelectronic and spin-related properties of semiconductor nanostructures in
magneticfields. SelectedTopics ofSemiconductor Physics andTechnology 105, Vereinzur
FörderungdesWalterSchottkyInstitutsderTechnischenUniversitätMünchene.V.,München
(2009)
3.T.Andlauer, P.Vogl,Full-bandenvelope-function approach for type-IIbroken-gap superlat-
tices.Phys.Rev.B80,035304(2009)

242 S.Birner
4.A.D. Andreev, E.P. O’Reilly, Theory of the electronic structure of GaN/AlN hexagonal
quantumdots.Phys.Rev.B62,15851–15870(2000)
5.T.P.Bahder,Eight-bandk(cid:3)pmodelofstrainedzinc-blendecrystals.Phys.Rev.B41,11992–
12001(1990)
6.B.A.Bernevig,T.L.Hughes,S.-C.Zhang,QuantumSpinHallEffectandTopologicalPhase
TransitionsinHgTeQuantumWells.Science314,1757–1761(2006)
7.G.L.Bir,G.E.Pikus,Symmetryandstrain-inducedeffectsinsemiconductors(JohnWiley&
Sons,NewYork,1974)
8.S.Birner,T.Zibold,T.Andlauer,T.Kubis,M.Sabathil,A.Trellakis,P.Vogl,nextnano:General
Purpose3-DSimulations.IEEETrans.ElectronDevices54,2137–2142(2007)
9.S.Boyer-Richard,F.Raouafi,A.Bondi,L.Pédesseau,C.Katan,J.-M.Jancu,J.Even,30-band
k(cid:3)pmethodforquantumsemiconductorheterostructures.Appl.Phys.Lett.98,251913(2011)
10.C. Brüne, A. Roth, E.G. Novik, M. König, H. Buhmann, E.M. Hankiewicz, W. Hanke,
J. Sinova, L.W. Molenkamp, Evidence for the ballistic intrinsic spin Hall effect in HgTe
nanostructures.NaturePhysics6,448–454(2010)
11.V.A.Burdov, Electronand HoleSpectra ofSiliconQuantum Dots.J. Exp.Theor. Phys.94,
411–418(2002)
12.M.G.Burt,Thejustificationforapplyingtheeffective-massapproximationtomicrostructures.
J.Phys.:Condens.Matter4,6651–6690(1992)
13.M.G.Burt,Fundamentalsofenvelopefunctiontheoryforelectronicstatesandphotonicmodes
innanostructures.J.Phys.:Condens.Matter11,R53–R83(1999)
14.M.Cardona,F.H.Pollak,Energy-BandStructureofGermaniumandSilicon:Thek(cid:3)pMethod.
Phys.Rev.142,530–543(1966)
15.X.Cartoixà,TheoreticalMethodsforSpintronicsinSemiconductorswithApplications,Ph.D.
dissertation,CaliforniaInstituteofTechnology,Pasadena,California(2003)
16.C.Y.-P. Chao, S.L. Chuang, Spin-orbit-coupling effects on the valence-band structure of
strainedsemiconductorquantumwells.Phys.Rev.B46,4110–4122(1992)
17.S.L.Chuang,C.S.Chang,k(cid:3)pmethodforstrainedwurtzitesemiconductors.Phys.Rev.B54,
2491–2504(1996)
18.M. Dankerl, A. Lippert, S. Birner, E.U. Stützel, M. Stutzmann, J.A. Garrido, Hydrophobic
interactionandchargeaccumulationatthediamond/electrolyteinterface.Phys.Rev.Lett.106,
196103(2011)
19.G.Dresselhaus, A.F.Kip,C.Kittel,CyclotronResonance ofElectronsandHolesinSilicon
andGermaniumCrystals.Phys.Rev.98,368–384(1955)
20.E.T. Edmonds, C.I. Pakes, L. Ley, Self-consistent solution of the Schrödinger–Poisson
equationsforhydrogen-terminateddiamond.Phys.Rev.B81,085314(2010)
21.H.Ehrenreich,A.W.Overhauser, ScatteringofHolesbyPhononsinGermanium.Phys.Rev.
104,331–342(1956)
22.T.Eissfeller,privatecommunication(2011)
23.T. Eissfeller, P. Vogl, Real-space multiband envelope-function approach without spurious
solutions.Phys.Rev.B84,195122(2011)
24.R. Eppenga, M.F.H. Schuurmans, S. Colak, New k(cid:3)p theory for GaAs/Ga 1(cid:2)x Al x As-type
quantumwells.Phys.Rev.B36,1554–1564(1987)
25.V.A. Fonoberov, A.A. Balandin, Excitonic properties of strained wurtzite and zinc-blende
GaN/Al x Ga 1(cid:2)x Nquantumdots.J.Appl.Phys.94,7178–7186(2003)
26.B.A.Foreman,Effective-massHamiltonianandboundaryconditionsforthevalencebandsof
semiconductormicrostructures.Phys.Rev.B48,4964–4967(1993)
27.B.A.Foreman,Eliminationofspurioussolutionsfromeight-bandk(cid:3)ptheory.Phys.Rev.B56,
R12748–R12751(1997)
28.E.Gheeraert,S.Koizumi,T.Teraji,H.Kanda,ElectronicStatesofBoronandPhosphorusin
Diamond.Phys.StatusSolidiA174,39–51(1999)
29.C.H.Grein,P.M.Young,M.E.Flatté,H.Ehrenreich,LongwavelengthInAs/InGaSbinfrared
detectors:Optimizationofcarrierlifetimes.J.Appl.Phys.78,7143–7152(1995)

6 TheMulti-Bandk(cid:3)pHamiltonianforHeterostructures:ParametersandApplications 243
30.S. Hackenbuchner, Elektronische Struktur von Halbleiter-Nanobauelementen im thermody-
namischen Nichtgleichgewicht. Selected Topics of Semiconductor Physics and Technology
48,VereinzurFörderungdesWalterSchottkyInstitutsderTechnischenUniversitätMünchen
e.V.,München(2002)
31.J.C. Hensel, G. Feher, Cyclotron Resonance Experiments in Uniaxially Stressed Silicon:
Valence Band Inverse Mass Parameters and Deformation Potentials. Phys. Rev. 129, 1041–
1062(1963)
32.J.M.Hinckley,J.Singh,Holetransporttheoryinpseudomorphic Si 1(cid:2)x Ge x alloysgrownon
Si(001)substrates.Phys.Rev.B41,2912–2926(1990)
33.J.-M.Jancu,R.Scholz,F.Beltram,F.Bassani,Empiricalspds(cid:3) tight-bindingcalculationfor
cubicsemiconductors:Generalmethodandmaterialparameters.Phys.Rev.B57,6493–6507
(1998)
34.P.Lawaetz,Valence-Band ParametersinCubicSemiconductors. Phys.Rev.B4,3460–3467
(1971)
35.R.B.Lehoucq,D.C.Sorensen,C.Yang,ARPACKUsers’Guide:SolutionofLarge-ScaleEigen-
valueProblemswithImplicitlyRestartedArnoldiMethods(SIAMPublications,Philadelphia,
1998)
36.L.C.LewYanVoon,M.Willatzen,Thek(cid:3)pmethod–ElectronicPropertiesofSemiconductors
(Springer,Berlin,2009)
37.J.P.Loehr,Parameterconsistencyinmultienergetick(cid:3)pmodels.Phys.Rev.B52,2374–2380
(1995)
38.J. Los, A. Fasolino, A. Catellani, Generalization of the k(cid:3)p approach for strained layered
semiconductorstructuresgrownonhigh-index-planes.Phys.Rev.B53,4630–4648(1996)
39.S.Luryi,Quantumcapacitancedevices:GeneralTheory.Appl.Phys.Lett.52,501–503(1988)
40.J.M.Luttinger,QuantumTheoryofCyclotronResonanceinSemiconductors:GeneralTheory.
Phys.Rev.102,1030–1039(1956)
41.J.M.Luttinger,W.Kohn,MotionofElectronsandHolesinPerturbedPeriodicFields.Phys.
Rev.97,869–883(1955)
42.F.Mireles,S.E.Ulloa,OrderedHamiltonianandmatchingconditionsforheterojunctionswith
wurtzitesymmetry:GaN/Al x Ga 1(cid:2)x Nquantumwells.Phys.Rev.B60,13659–13667(1999)
43.nextnano:Thenextnanosoftwarecanbeobtainedfromhttp://www.nextnano.com(2011)
44.E.G. Novik, A. Pfeuffer-Jeschke, T. Jungwirth, V. Latussek, C.R. Becker, G. Landwehr,
H.Buhmann,L.W.Molenkamp,BandstructureofsemimagneticHg 1(cid:2)y Mn y Tequantumwells.
Phys.Rev.B72,035321(2005)
45.P.Pfeffer,W.Zawadzki,Five-levelk(cid:3)pmodelfortheconductionandvalencebandsofGaAs
andInP.Phys.Rev.B53,12813–12828(1996)
46.C.R. Pidgeon, R.N. Brown, Interband Magneto-Absorption and Faraday Rotation in InSb.
Phys.Rev.146,575–583(1966)
47.C.J. Rauch, Millimeter Cyclotron Resonance Experiments in Diamond. Phys. Rev. Lett. 7,
83–84(1961)
48.C.J. Rauch, Millimetre cyclotron resonance in diamond. Proceedings of the International
Conference on Semiconductor Physics, Exeter (The Institute of Physics and the Physical
Society,London),276–280(1962)
49.L. Reggiani, D. Waechter, S. Zukotynski, Hall-coefficient factor and inverse valence-band
parametersofholesinnaturaldiamond.Phys.Rev.B128,3550–3555(1983)
50.S.Richard,F.Aniel,G.Fishman,Energy-band structureofGe,Si,andGaAs:Athirty-band
k(cid:3)pmethod.Phys.Rev.B70,235204(2004)
51.A. Trellakis, T. Zibold, S. Andlauer, S. Birner, R.K. Smith, R. Morschl, P. Vogl, The 3D
nanometerdeviceprojectnextnano:Concepts,methods,results.J.Comput.Electron.5,285–
289(2006)
52.C.G.VandeWalle,Bandlineupsanddeformationpotentialsinthemodel-solidtheory.Phys.
Rev.B39,1871–1883(1989)
53.R.G.Veprek,S.Steiger,B.Witzigmann,Ellipticityandthespurioussolutionproblemofk(cid:3)p
envelopefunctions.Phys.Rev.B76,165320(2007)

244 S.Birner
54.I.Vurgaftman,J.R.Meyer,L.R.Ram-Mohan,BandparametersforIII-Vcompoundsemicon-
ductorsandtheiralloys.J.Appl.Phys.89,5815–5875(2001)
55.M. Willatzen, M. Cardona, N.E. Christensen, Linear muffin-tin-orbital and k(cid:3)pcalculations
ofeffectivemassesandbandstructureofsemiconductingdiamond.Phys.Rev.B50,18054–
18059(1994)
56.P.Y. Yu, M. Cardona, Fundamentals of Semiconductors: Physics and Materials Properties
(Springer,Berlin,1999)
57.A.Zakharova,S.T.Yen,K.A.Chao,Hybridizationofelectron,light-hole,andheavy-holestates
inInAs/GaSbquantumwells.Phys.Rev.B64,235332(2001)
58.T. Zibold, Semiconductor based quantum information devices: Theory and simulations.
Selected Topics of Semiconductor Physics and Technology 87, Verein zur Förderung des
WalterSchottkyInstitutsderTechnischenUniversitätMünchene.V.,München(2007)

Part IV
| Advanced | Mathematical | Topics |
| -------- | ------------ | ------ |