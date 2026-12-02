{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!```````````````````````````````````````````````````````````````````````````````````````````````````````````````
!````````````````````````````````````OOOOOOO`````````OOOOOOO``````````OOOOOOO```````````````````````````````````
!````````````````````````````````````O``````O````````O``````O````````O```````O``````````````````````````````````
!````````````````````````````````````O``````O````````O``````O````````O``````````````````````````````````````````
!````````````````````````````````````OOOOOOO`````````OOOOOOO``````````OOOOOOO```````````````````````````````````
!````````````````````````````````````O`````O`````````O``````O````````````````O``````````````````````````````````
!````````````````````````````````````O``````O````````O``````O````````O```````O``````````````````````````````````
!````````````````````````````````````O```````O```````OOOOOOO``````````OOOOOOO```````````````````````````````````
!```````````````````````````````````````````````````````````````````````````````````````````````````````````````
!
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!
!
!
!
!
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!
!  Discussion:
!
!             SRBSV91 is a software which calculates a RBS energy spectrum of a bidimensional sample
!
!                 - it opens an input file "SRBS.DON" which describe the experiment and the sample
!
!                 - it generates:
!                                 - an output file "RRB-full-spectrum.TXT" which corresponds to the RBS spectrum
!                                 - a short simulation report "RBS-report.TXT"
!                                 - subspectra of each element in the sample "RBS-LayerXX-ElemYY.TXT"
!
!~~~~~~~~~~~~
!
!
!  Language:
!
!             Free Pascal IDE for Win32
!             Target CPU: i386
!             Version 1.0.12 2017/02/13
!             (Compiler Version 3.0.2)
!
!             Download: https://www.freepascal.org/download.html
!
!
!~~~~~~~~~~~~
!
!
!  Modified:
!
!             September 29, 2026
!
!~~~~~~~~~~~~
!
!
!  Author:
!
!             Denis Jalabert
!	      UGA, CEA, IRIG-MEM
!	      denis.jalabert@cea.fr
!~~~~~~~~~~~~
}

{ Compilation directives }

{$M 16384, 0, 655360}
{$I-,R-,Q-,INLINE ON}
{$OPTIMIZATION ON}
{$SMARTLINK ON}

{ Standard Free Pascal Libraries }

uses crt, dos, math;


{
```````````````````````````````````````````````````````````````````````````````````````````````````````````````
`````OOOOOOO````OOOOOOO````OO``````O````OOOOOOO````OOOOOOOOO`````OOOOO`````OO``````O```OOOOOOOOO````OOOOOOO````
````O``````````O```````O```O`O`````O```O```````O```````O````````O`````O````O`O`````O```````O```````O```````O```
````O``````````O```````O```O``O````O```O```````````````O```````O```````O```O``O````O```````O```````O```````````
````O``````````O```````O```O```O```O````OOOOOOO````````O```````OOOOOOOOO```O```O```O```````O````````OOOOOOO````
````O``````````O```````O```O````O``O```````````O```````O```````O```````O```O````O``O```````O```````````````O```
````O``````````O```````O```O`````O`O```O```````O```````O```````O```````O```O`````O`O```````O```````O```````O```
`````OOOOOOO````OOOOOOO````O``````OO````OOOOOOO````````O```````O```````O```O``````OO```````O````````OOOOOOO````
```````````````````````````````````````````````````````````````````````````````````````````````````````````````
}

Const
      Version = '9.1.0 of September 29, 2026';
      NbCouchesMax = 99;
      NbElemMax = 20;
      Zmax = 96;
      EnergieMin = 10;   {keV}
      EnergieMax = 2500; {keV}
      CanaldebE = 125;
      NbCanalE = 1250;
      mHe4 = 4.0026;
      mH   = 1.00727;
      mD   = 2.01410;
      mC   = 12.0;

{
```````````````````````````````````````````````````````````````````````````````````````````````````````````````
```````O```````````O`````OOOOO`````OOOOOOO````O`````OOOOO`````OOOOOOO````O``````````OOOOOOOO````OOOOOOO````````
````````O`````````O`````O`````O````O``````O```O````O`````O````O``````O```O``````````O``````````O```````O```````
`````````O```````O`````O```````O```O``````O```O```O```````O```O``````O```O``````````O``````````O```````````````
``````````O`````O``````OOOOOOOOO```OOOOOOO````O```OOOOOOOOO```OOOOOOO````O``````````OOOO````````OOOOOOO````````
```````````O```O```````O```````O```O````O`````O```O```````O```O``````O```O``````````O``````````````````O```````
````````````O`O````````O```````O```O`````O````O```O```````O```O``````O```O``````````O``````````O```````O```````
`````````````O`````````O```````O```O``````O```O```O```````O```OOOOOOO````OOOOOOOO```OOOOOOOO````OOOOOOO````````
```````````````````````````````````````````````````````````````````````````````````````````````````````````````
}

var
    miso,piso : array[0..95,1..10] of real;
    niso : array[0..95] of integer;
    fich : text;
    f : file;
    Spectre : array[CanaldebE..NbCanalE] of extended;
    Gauss : array[-500..500] of extended;
    nmat,iE,iEi,u,i,Zinc,n,NbCouches,iso : integer;
    Drad,BorneE,BorneEi,AAi,BBi,CCi,AA,BB,CC : extended;
    PasE,DeltaE,KM1,KM2,CoefStragg,CoefBruit,CoefCinemat,sigma : extended;
    l,dl,En1,En12,Espectre,Coef2 : extended;
    ligne : string;
    abr : array[0..95] of string[2];
    nom : array[0..95] of string[13];
    masses : array[0..95] of real;
    buf : array[0..64] of real;
    dE,E : array[0..64] of extended;
    dEdx : array[0..64,1..NbCouchesMax] of real;
    CoefK : array[1..NbElemMax,1..10] of extended;
    CoefSigRuth,F1 : array[1..NbElemMax] of extended;
    NbElemEch : array[1..NbCOuchesMax] of integer;
    OkElemEch : array[1..NbCOuchesMax] of boolean;
    ParInc : string[2];
    Emin,Seff,E1,MInc,EpTranche,Resol : extended;
    CoefA,CoefAller,CoefRetour,Teta,Phi,Psi,CosTeta,SinTeta : extended;
    NormEch,CoefS2,EpEch,RoEch,Ro2Ech,Zmoy,CoefB : array[1..NbCouchesMax] of extended;
    Laller,Lretour : array[0..NbCouchesMax] of extended;
    Ech : array[1..NbElemMax,1..NbCouchesMax] of string[2];
    ZEch : array[1..NbElemMax,1..NbCouchesMax] of integer;
    XEch : array[1..NbElemMax,1..NbCouchesMax] of real;
    t1 : real;

{
```````````````````````````````````````````````````````````````````````````````````````````````````````````````
````````OOOOOOOO```O```````O```OO``````O````OOOOOOO```OOOOOOOOO```O````OOOOOOO````OO``````O````OOOOOOO`````````
````````O``````````O```````O```O`O`````O```O``````````````O```````O```O```````O```O`O`````O```O```````O````````
````````O``````````O```````O```O``O````O```O``````````````O```````O```O```````O```O``O````O```O````````````````
````````OOOO```````O```````O```O```O```O```O``````````````O```````O```O```````O```O```O```O````OOOOOOO`````````
````````O``````````O```````O```O````O``O```O``````````````O```````O```O```````O```O````O``O```````````O````````
````````O``````````O```````O```O`````O`O```O``````````````O```````O```O```````O```O`````O`O```O```````O````````
````````O```````````OOOOOOO````O``````OO````OOOOOOO```````O```````O````OOOOOOO````O``````OO````OOOOOOO`````````
```````````````````````````````````````````````````````````````````````````````````````````````````````````````


!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!                                 returns the CPU time
!
!~~~~~~~~~~~~
}

function timer:real;
var h,m,s,c : word;
begin
gettime(h,m,s,c);timer:=(3600.0*h)+(60.0*m)+(1.0*s)+(0.01*c)
end;
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!                                 returns the date
!
!~~~~~~~~~~~~
}
function date:string;
var j,m,a,d : word;
    st : string[4];
    reponse : string;
begin
getdate(a,m,j,d);
case m of
  1:reponse:='January ';
  2:reponse:='February ';
  3:reponse:='March ';
  4:reponse:='April ';
  5:reponse:='May ';
  6:reponse:='June ';
  7:reponse:='July ';
  8:reponse:='August ';
  9:reponse:='September ';
 10:reponse:='October ';
 11:reponse:='November ';
 12:reponse:='December ';
 end;
str(j,st);reponse:=reponse+st+', ';
str(a,st);date:=reponse+st
end;
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!                                 returns the time
!
!~~~~~~~~~~~~
}
function heure:string;
var h,m,s,c : word;
    st : string[4];
    reponse : string;
begin
gettime(h,m,s,c);
str(h,st);if h<10 then st:='0'+st;
reponse:=st+'h ';
str(m,st);if m<10 then st:='0'+st;
reponse:=reponse+st+'m ';
str(s,st);if s<10 then st:='0'+st;
heure:=reponse+st+'s'
end;

{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!                                 returns the lowcase character of character Ch
!
!~~~~~~~~~~~~
}
Function LowCase(Ch : Char) : Char;
Var nu : integer;
begin
nu:=Ord(Ch);if (nu>=65)and(nu<=90) then LowCAse:=Chr(nu+32) else LowCase:=Ch
end;

{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!                                 Interpolates the value of dEdx at energy En
!                                 from the dEdx[i,n] data, given at energies En[i] in layer n
!
!~~~~~~~~~~~~
}

Function InterPoldEdx(En : extended) : extended;
var i : integer;
    AA,BB,CC,DD,x1,y1,x2,y2,x3,y3 : extended;
begin
i:=1;repeat Inc(i) until (En<E[i])or(i=64);
X1:=E[i-2];x2:=E[i-1];x3:=E[i];
Y1:=dEdx[i-2,n];Y2:=dEdx[i-1,n];Y3:=dEdx[i,n];
dd:=(y3-y1)/(x3-x1);
AA:=(DD-((y2-y1)/(x2-x1)))/(x3-x2);
BB:=DD-(AA*(x3+x1));
CC:=y1-(BB*X1)-(AA*sqr(X1));
InterPoldEdx:=AA*sqr(En)+BB*En+CC
end;

{
```````````````````````````````````````````````````````````````````````````````````````````````````````````````
````OOOOOOO```OOOOOOO````OOOOOOO````OOOOOOO``OOOOOOOO``OOOOOOO`````O```````O``OOOOOOO```OOOOOOOO```OOOOOOO`````
````O``````O``O``````O``O```````O``O`````````O`````````O``````OO```O```````O``O``````O``O`````````O```````O````
````O``````O``O``````O``O```````O``O`````````O`````````O````````O``O```````O``O``````O``O`````````O````````````
````OOOOOOO```OOOOOOO```O```````O``O`````````OOOO``````O````````O``O```````O``OOOOOOO```OOOO```````OOOOOOO`````
````O`````````O````O````O```````O``O`````````O`````````O````````O``O```````O``O````O````O`````````````````O````
````O`````````O`````O```O```````O``O`````````O`````````O``````OO```O```````O``O`````O```O`````````O```````O````
````O`````````O``````O```OOOOOOO````OOOOOOO``OOOOOOOO``OOOOOOO``````OOOOOOO```O``````O``OOOOOOOO```OOOOOOO`````
```````````````````````````````````````````````````````````````````````````````````````````````````````````````
}

{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!                                 returns error messages to the screen
!
!~~~~~~~~~~~~
}
Procedure Error(i,j : integer;S : string);
begin
writeln;writeln('---------- ERROR ----------');writeln;textcolor(36);
case i of
  0:writeln(S);
  1:writeln('The file ',S,' not found!!!');
  2:writeln('The incident particle ',S,' is invalid!!!');
  4:writeln('The energy of the ions must be ',S,' ',j,' keV!!!');
  6:writeln('The spectrum ',S,' exceeds ',j,' channels!!!');
  7:writeln('The horizontal target/detector angle (Pi-Theta-Phi) must be ',S,' ',j,' deg');
  8:writeln('The vertical target/beam angle must be ',S,' ',j,' deg');
  9:writeln('The horizontal target/beam angle must be ',S,' ',j,' deg');
 10:writeln('The horizontal detector/beam angle must be ',S,' ',j,' deg');
 11:writeln('The detector resolution must be ',S,' ',(0.1*j):1:3,' keV');
 12:writeln('The thickness of a slice must be ',S,' ',j,' micron');
 13:if j>1 then
       writeln(j,' stoichiometries are missing for ',S)
    else
       writeln(j,' stoichiometry are missing for ',S);
 15:writeln('The number of layers must be less than or equal to ',j,' !');
 16:writeln('The thickness of layer ',j,' must be greater than 0.0!!!');
  end;
textcolor(14);writeln;Write('Hit Enter to exit the program ');readln;halt(1);
end;

{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!                                 Tests the presence of file "Nom"
!                    TesteFichier for ASCII files and TesteFile for binary files
!
!~~~~~~~~~~~~
}

procedure TesteFichier(Nom : string);
begin
{$I-}
assign(fich,Nom);reset(fich);close(fich);
{$I+}
if IOResult<>0 then Error(1,0,Nom);
reset(fich)
end;

procedure TesteFile(Nom : string);
begin
{$I-}
assign(f,Nom);reset(f,1);close(f);
{$I+}
if IOResult<>0 then Error(1,0,Nom)
end;

{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!                                Read the isotopic masses and isotopic abundances
!
!~~~~~~~~~~~~
}
Procedure lireIso;
var   i,j,n : integer;
begin
TesteFichier('isotopes.DAT');
for i:=0 to 95 do
    begin
    read(fich,n);niso[i]:=n;
    for j:=1 to n do read(fich,miso[i,j],piso[i,j]);
    readln(fich)
    end;
close(fich)
end;


{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!                 Initializes parameters and periodic table
!
!~~~~~~~~~~~~
}
Procedure LitPeriodic;
var j : integer;
var A,X,Y,Ymem,Integ : extended;

begin
LireIso;
Drad:=Pi/180.0;
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!                 Integrates a Gaussian curve to take into account the finite energy resolution
!                 of the detector as well as the straggling
!
!~~~~~~~~~~~~
}
A:=0.001994712545844379;
{A:=0.0025/sqrt(2.0*Pi)/0.499999713282705;}
Integ:=0.0;X:=0.0;Ymem:=A;Gauss[0]:=0.0;
for j:=1 to 500 do
   begin
   X:=X+0.01;Y:=A*exp(-0.5*sqr(x));
   Integ:=Integ+(Y+Ymem);Ymem:=Y;
   Gauss[j]:=Integ;Gauss[-j]:=-Integ
   end;
abr[0]:='D ';nom[0]:='Deuterium    ';masses[0]:=2.01410;
abr[1]:='H ';nom[1]:='Hydrogen     ';masses[1]:=1.00797;
abr[2]:='He';nom[2]:='Helium       ';masses[2]:=4.00260;
abr[3]:='Li';nom[3]:='Lithium      ';masses[3]:=6.93900;
abr[4]:='Be';nom[4]:='Beryllium    ';masses[4]:=9.01220;
abr[5]:='B ';nom[5]:='Boron        ';masses[5]:=10.81100;
abr[6]:='C ';nom[6]:='Carbon       ';masses[6]:=12.01115;
abr[7]:='N ';nom[7]:='Nitrogen     ';masses[7]:=14.00670;
abr[8]:='O ';nom[8]:='Oxygen       ';masses[8]:=15.99940;
abr[9]:='F ';nom[9]:='Fluorine     ';masses[9]:=18.99840;
abr[10]:='Ne';nom[10]:='Neon         ';masses[10]:=20.18300;
abr[11]:='Na';nom[11]:='Sodium       ';masses[11]:=22.98980;
abr[12]:='Mg';nom[12]:='Magnesium    ';masses[12]:=24.31200;
abr[13]:='Al';nom[13]:='Aluminum     ';masses[13]:=26.98150;
abr[14]:='Si';nom[14]:='Silicon      ';masses[14]:=28.08600;
abr[15]:='P ';nom[15]:='Phosphorus   ';masses[15]:=30.97380;
abr[16]:='S ';nom[16]:='Sulfur       ';masses[16]:=32.06400;
abr[17]:='Cl';nom[17]:='Chlorine     ';masses[17]:=35.45300;
abr[18]:='Ar';nom[18]:='Argon        ';masses[18]:=39.94800;
abr[19]:='K ';nom[19]:='Potassium    ';masses[19]:=39.10200;
abr[20]:='Ca';nom[20]:='Calcium      ';masses[20]:=40.08000;
abr[21]:='Sc';nom[21]:='Scandium     ';masses[21]:=44.95600;
abr[22]:='Ti';nom[22]:='Titanium     ';masses[22]:=47.90000;
abr[23]:='V ';nom[23]:='Vanadium     ';masses[23]:=50.94200;
abr[24]:='Cr';nom[24]:='Chromium     ';masses[24]:=51.99600;
abr[25]:='Mn';nom[25]:='Manganese    ';masses[25]:=54.93800;
abr[26]:='Fe';nom[26]:='Iron         ';masses[26]:=55.84700;
abr[27]:='Co';nom[27]:='Cobalt       ';masses[27]:=58.93320;
abr[28]:='Ni';nom[28]:='Nickel       ';masses[28]:=58.71000;
abr[29]:='Cu';nom[29]:='Copper       ';masses[29]:=63.54000;
abr[30]:='Zn';nom[30]:='Zinc         ';masses[30]:=65.37000;
abr[31]:='Ga';nom[31]:='Gallium      ';masses[31]:=69.72000;
abr[32]:='Ge';nom[32]:='Germanium    ';masses[32]:=72.59000;
abr[33]:='As';nom[33]:='Arsenic      ';masses[33]:=74.92160;
abr[34]:='Se';nom[34]:='Selenium     ';masses[34]:=78.96000;
abr[35]:='Br';nom[35]:='Bromine      ';masses[35]:=79.90900;
abr[36]:='Kr';nom[36]:='Krypton      ';masses[36]:=83.80000;
abr[37]:='Rb';nom[37]:='Rubidium     ';masses[37]:=85.47000;
abr[38]:='Sr';nom[38]:='Strontium    ';masses[38]:=87.62000;
abr[39]:='Y ';nom[39]:='Yttrium      ';masses[39]:=88.90500;
abr[40]:='Zr';nom[40]:='Zirconium    ';masses[40]:=91.22000;
abr[41]:='Nb';nom[41]:='Niobium      ';masses[41]:=92.90600;
abr[42]:='Mo';nom[42]:='Molybdenum   ';masses[42]:=95.94000;
abr[43]:='Tc';nom[43]:='Technetium   ';masses[43]:=98.00000;
abr[44]:='Ru';nom[44]:='Ruthenium    ';masses[44]:=101.07000;
abr[45]:='Rh';nom[45]:='Rhodium      ';masses[45]:=102.90500;
abr[46]:='Pd';nom[46]:='Palladium    ';masses[46]:=106.40000;
abr[47]:='Ag';nom[47]:='Silver       ';masses[47]:=107.87000;
abr[48]:='Cd';nom[48]:='Cadmium      ';masses[48]:=112.40000;
abr[49]:='In';nom[49]:='Indium       ';masses[49]:=114.82000;
abr[50]:='Sn';nom[50]:='Tin          ';masses[50]:=118.69000;
abr[51]:='Sb';nom[51]:='Antimony     ';masses[51]:=121.75000;
abr[52]:='Te';nom[52]:='Tellurium    ';masses[52]:=127.60000;
abr[53]:='I ';nom[53]:='Iodine       ';masses[53]:=126.90400;
abr[54]:='Xe';nom[54]:='Xenon        ';masses[54]:=131.30000;
abr[55]:='Cs';nom[55]:='Cesium       ';masses[55]:=132.90500;
abr[56]:='Ba';nom[56]:='Barium       ';masses[56]:=137.34000;
abr[57]:='La';nom[57]:='Lanthanum    ';masses[57]:=138.91000;
abr[58]:='Ce';nom[58]:='Cerium       ';masses[58]:=140.12000;
abr[59]:='Pr';nom[59]:='Praseodymium ';masses[59]:=140.90700;
abr[60]:='Nd';nom[60]:='Neodymium    ';masses[60]:=144.24000;
abr[61]:='Pm';nom[61]:='Promethium   ';masses[61]:=147.00000;
abr[62]:='Sm';nom[62]:='Samarium     ';masses[62]:=150.35000;
abr[63]:='Eu';nom[63]:='Europium     ';masses[63]:=151.96000;
abr[64]:='Gd';nom[64]:='Gadolinium   ';masses[64]:=157.25000;
abr[65]:='Tb';nom[65]:='Terbium      ';masses[65]:=158.92400;
abr[66]:='Dy';nom[66]:='Dysprosium   ';masses[66]:=162.50000;
abr[67]:='Ho';nom[67]:='Holmium      ';masses[67]:=164.93000;
abr[68]:='Er';nom[68]:='Erbium       ';masses[68]:=167.26000;
abr[69]:='Tm';nom[69]:='Thulium      ';masses[69]:=168.93400;
abr[70]:='Yb';nom[70]:='Ytterbium    ';masses[70]:=173.04000;
abr[71]:='Lu';nom[71]:='Lutetium     ';masses[71]:=174.97000;
abr[72]:='Hf';nom[72]:='Hafnium      ';masses[72]:=178.49000;
abr[73]:='Ta';nom[73]:='Tantalum     ';masses[73]:=180.94800;
abr[74]:='W ';nom[74]:='Tungsten     ';masses[74]:=183.85000;
abr[75]:='Re';nom[75]:='Rhenium      ';masses[75]:=186.20000;
abr[76]:='Os';nom[76]:='Osmium       ';masses[76]:=190.20000;
abr[77]:='Ir';nom[77]:='Iridium      ';masses[77]:=192.20000;
abr[78]:='Pt';nom[78]:='Platinum     ';masses[78]:=195.09000;
abr[79]:='Au';nom[79]:='Gold         ';masses[79]:=196.96700;
abr[80]:='Hg';nom[80]:='Mercury      ';masses[80]:=200.59000;
abr[81]:='Tl';nom[81]:='Thallium     ';masses[81]:=204.37000;
abr[82]:='Pb';nom[82]:='Lead         ';masses[82]:=207.19000;
abr[83]:='Bi';nom[83]:='Bismuth      ';masses[83]:=208.98000;
abr[84]:='Po';nom[84]:='Polonium     ';masses[84]:=209.98300;
abr[85]:='At';nom[85]:='Astatine     ';masses[85]:=210.00000;
abr[86]:='Rn';nom[86]:='Radon        ';masses[86]:=222.00000;
abr[87]:='Fr';nom[87]:='Francium     ';masses[87]:=223.00000;
abr[88]:='Ra';nom[88]:='Radium       ';masses[88]:=226.00000;
abr[89]:='Ac';nom[89]:='Actinium     ';masses[89]:=227.00000;
abr[90]:='Th';nom[90]:='Thorium      ';masses[90]:=232.03800;
abr[91]:='Pa';nom[91]:='Protactinium ';masses[91]:=231.00000;
abr[92]:='U ';nom[92]:='Uranium      ';masses[92]:=238.03000;
abr[93]:='Np';nom[93]:='Neptunium    ';masses[93]:=237.00000;
abr[94]:='Pu';nom[94]:='Plutonium    ';masses[94]:=242.00000;
abr[95]:='Am';nom[95]:='Americium    ';masses[95]:=243.00000
end;

{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!                                            Reads the input file
!
!~~~~~~~~~~~~
}
Procedure LitFichierEntree;
var st : string[33];
    i,j,k : integer;
    SommeZ,Somme,a : extended;

procedure ReadSt33;
begin
read(fich,st);readln(fich,ligne);
while (ligne[1]=' ')or(ligne[1]=Chr(9)) do ligne:=copy(ligne,2,33);
while (ligne[length(ligne)]=' ')or(ligne[length(ligne)]=Chr(9)) do ligne:=copy(ligne,1,length(ligne)-1)
end;

begin
FillChar(Spectre,sizeof(Spectre),#0);
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!                                 Abscissa E[j] of the stopping power data dEdx[j,n] of element n
!
!~~~~~~~~~~~~
}
E[0]:=0.0;E[62]:=2000.0;E[63]:=2250.0;E[64]:=2500.0;
for j:=1 to 9 do E[j]:=9.0+(1.0*j);
for j:=10 to 18 do E[j]:=-5.0+(2.5*j);
for j:=19 to 24 do E[j]:=-50.0+(5.0*j);
for j:=25 to 35 do E[j]:=-170.0+(10.0*j);
for j:=36 to 44 do E[j]:=-700.0+(25.0*j);
for j:=45 to 50 do E[j]:=-1800.0+(50.0*j);
for j:=51 to 61 do E[j]:=-4300.0+(100.0*j);
for j:=0 to 63 do dE[j]:=1.0/(E[j+1]-E[j]);
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!                                 Tests the presence of the input file 'SRBS.DON', open it and read it
!
!~~~~~~~~~~~~
}
TesteFichier('SRBS.DON');

{ Incident particle (He/C/D/H) : He }

ReadSt33;
ParInc:=ligne;ParInc[1]:=UpCase(ParInc[1]);
if length(ParInc)=2 then ParInc[2]:=LowCase(ParInc[2]);

if (ParInc<>'C')and(ParInc<>'He')and(ParInc<>'H')and(ParInc<>'D') then Error(2,0,ParInc);
if ParInc='C' then begin mInc:=mC;Zinc:=6 end;
if ParInc='He' then begin mInc:=mHe4;Zinc:=2 end;
if ParInc='H' then begin mInc:=mH;Zinc:=1 end;
if ParInc='D' then begin mInc:=mD;Zinc:=1 end;

{ Incident ion energy    (keV) : 2000.000 }

ReadSt33;
Val(ligne,E1,j);
if (E1<EnergieMin) then Error(4,EnergieMin,'greater than');
if (E1>EnergieMax) then Error(4,EnergieMax,'lower than');

{ Background coefficient  : 1.0 }

ReadSt33;
Val(ligne,CoefBruit,j);

{ Detector angle   (degrees) : 165.00 }

ReadSt33;
Val(ligne,Teta,j);
if (Teta<=0.0) then Error(10,0,'greater than');
if (Teta>180.0) then Error(10,180,'less than');

{ Horizontal target angle (degrees) : 0.000 }

ReadSt33;
Val(ligne,Phi,j);
if (Phi<-89) then Error(9,-89,'greater than');
if (Phi>89.0) then Error(9,89,'less than');
if (180.0-Teta-Phi)>=89.0 then Error(7,89,'less than');
if (180.0-Teta-Phi)<=-89.0 then Error(7,-89,'greater than');

{ Vertical target angle  (degrees) : 0.000 }

ReadSt33;
Val(ligne,Psi,j);
if (Psi<-89) then Error(8,-89,'greater than');
if (Psi>89.0) then Error(8,89,'less than');

{ Detector energy resolution (keV) : 15.0 }

ReadSt33;
Val(ligne,Resol,j);
if (Resol<=0.1) then Error(11,1,'greater than');
if (Resol>1000.0) then Error(11,10000,'lower than');

{ Slice thickness (micron) : 0.002 }

ReadSt33;
Val(ligne,EpTranche,j);
if (EpTranche<=0.0) then Error(12,0,'greater than');
if (EpTranche>1.0) then Error(12,1,'lower than');

{ Sample number of layers  : 1 }

ReadSt33;
Val(ligne,NbCouches,j);
if (NbCouches<1) then Error(0,0,'The number of layers must be greater than or equal to 1!!!');
if (NbCouches>NbCouchesMax) then Error(15,NbCouchesMax,' ');
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!                                 Description of each layer
!
!~~~~~~~~~~~~
}
for n:=1 to NbCouches do
begin
{ Symbols of elements   (1..20) : c     h }

ReadSt33;
NbElemEch[n]:=0;Somme:=0.0;
repeat
  while (ligne[1]=' ')and(length(ligne)>1) do ligne:=copy(ligne,2,256);
  if length(ligne)<>0 then
     begin
     Inc(NbElemEch[n]);
     Ech[NbElemEch[n],n]:=copy(ligne,1,2);ligne:=copy(ligne,3,256);
     if length(Ech[NbElemEch[n],n])=1 then Ech[NbElemEch[n],n]:=Ech[NbElemEch[n],n]+' ';
     Ech[NbElemEch[n],n][1]:=UpCase(Ech[NbElemEch[n],n][1]);Ech[NbElemEch[n],n][2]:=LowCase(Ech[NbElemEch[n],n][2]);
     i:=-1;repeat i:=i+1 until (i=Zmax)or(Ech[NbElemEch[n],n]=abr[i]);
     if i=Zmax then Error(0,0,'The element *'+Ech[NbElemEch[n],n]+'* is unknown!!!');
     ZEch[NbElemEch[n],n]:=i
     end;
until (length(ligne)=0)or(NbElemEch[n]=NbElemMax);
if NbElemEch[n]=0 then Error(0,0,'The sample contains no elements???');

{ Composition                : 0.685 0.315 }

ReadSt33;
k:=0;
repeat
  while (ligne[1]=' ')and(length(ligne)>1) do ligne:=copy(ligne,2,256);
  if length(ligne)<>0 then
     begin
     Inc(k);j:=Pos(' ',ligne);if j=0 then j:=256;
     st:=copy(ligne,1,j-1);ligne:=copy(ligne,j+1,270);Val(st,XEch[k,n],j);
     Somme:=Somme+XEch[k,n];
     if XEch[k,n]<0.0 then Error(0,0,'The stoichiometry of the element '+Ech[k,n]+' must be positive or zero!!!')
     end;
until (length(ligne)=0)or(k=NbElemEch[n]);
if k<>NbElemEch[n] then Error(13,NbElemEch[n]-k,'The sample???');

for i:=1 to k do XEch[i,n]:=XEch[i,n]/Somme;

SommeZ:=0.0;for i:=1 to k do begin J:=Zech[i,n];if J=0 then J:=1;SommeZ:=SommeZ+(XEch[i,n]*J) end;Zmoy[n]:=SommeZ;

{ Normalisation              : 2.0 }

ReadSt33;
Val(ligne,NormEch[n],j);if NormEch[n]<1.0 then NormEch[n]:=1.0;

{ Sample density (1.0E22 molecules/cm3) : 12.6863 }

ReadSt33;
Val(ligne,RoEch[n],j);RoEch[n]:=RoEch[n]*Somme;
if (RoEch[n]<=0.0) then Error(0,0,'The sample density must be greater than 0.0!!!');

{ Layer thickness (micron) : 2.0 }

ReadSt33;
Val(ligne,EpEch[n],j);if (EpEch[n]<=0.0) then Error(16,n,' ');
end;

close(fich);

{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!                                 Generates a short report file 'RBS-report.TXT'
!
!~~~~~~~~~~~~
}
assign(fich,'RBS-report.TXT');rewrite(fich);
writeln(fich,'~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~');
writeln(fich);
Writeln(fich,' RBS simulation report -  Version ',Version);
Writeln(fich,'                          (',Nbcouchesmax,' layers max , ',NbElemmax,' elements max)');writeln(fich);
Write(fich,' RBS measurement carried out with a ',(0.001*E1):1:1,' MeV ');
if ParInc='H' then write(fich,'Hydrogen');
if ParInc='D' then write(fich,'Deuterium');
if ParInc='He' then write(fich,'Helium');
if ParInc='C' then write(fich,'Carbon');
writeln(fich,' beam');writeln(fich);
writeln(fich,' Simulation performed on ',date,' at ',heure);writeln(fich);
writeln(fich,' Number of layers in the sample : ',NbCouches);writeln(fich);
writeln(fich,'----------------------------------------------------------------------');


for n:=1 to NbCouches do
begin
str(n,st);while length(st)<3 do st:=' '+st;
Ro2Ech[n]:=0.0;
if (NbElemEch[n]=1) then
    writeln(fich,' Number of element within layer   ',st,' : ',NbElemEch[n])
else
    writeln(fich,' Number of elements within layer  ',st,' : ',NbElemEch[n]);
for j:=1 to NbElemEch[n] do
   begin
   Ro2Ech[n]:=Ro2Ech[n]+(XEch[j,n]*masses[ZEch[j,n]]);
   if j=1 then write(fich,' Composition') else write(fich,'            ');
   write(fich,'      ',Nom[ZEch[j,n]],' (');
   if ZEch[j,n]<10 then write(fich,' ');
   write(fich,ZEch[j,n],')  :  ');
   if XEch[j,n]<10.0 then write(fich,' ');
   a:=XEch[j,n]*EpEch[n]*RoEch[n]*1.0E18;
   k:=0;repeat a:=a/10.0;inc(k) until a<10.0;
   writeln(fich,XEch[j,n]*NormEch[n]:1:5,'  (',a:1:4,' E',k,' ',abr[ZEch[j,n]],'/cm2)')
   end;
Ro2Ech[n]:=Ro2Ech[n]*RoEch[n]/60.221367;
writeln(fich,' Layer ',st,' thickness : ',EpEch[n]:1:4,' um');
writeln(fich,' Layer ',st,' density   : ',RoEch[n]/NormEch[n]:1:4,' E22 molecules/cm3');
writeln(fich,'                     : ',Ro2Ech[n]:1:4,' g/cm3');
writeln(fich,'----------------------------------------------------------------------')
end;
writeln(fich,' Energy of incident ions (E1)    : ',E1:1:1,' keV');
writeln(fich,' Surface resolution              : ',Resol:1:1,' keV');
writeln(fich);
writeln(fich,' Detector/beam angle             : ',Teta:1:1,' degres');
writeln(fich,' Horizontal target/beam angle    : ',Phi:1:1,' degres');
writeln(fich,' Vertical target/beam angle      : ',Psi:1:1,' degres');
writeln(fich,' Slice thickness                 : ',EpTranche:1:4,' um');
writeln(fich,'~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~');
close(fich);

{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!         Reads the stopping power data and calculates the average stopping power of each layer
!
!~~~~~~~~~~~~
}
CosTeta:=Cos(Drad*Teta);
SinTeta:=Sin(Drad*Teta);

KM1:=Minc*CosTeta;
KM2:=sqr(MInc*SinTeta);
CoefCinemat:=750000000.0*sqr(Zinc/(2.0*sqr(SinTeta)));

Sigma:=1.0/Cos(Drad*Psi);
CoefAller:=Sigma/Cos(Drad*Phi);
CoefRetour:=Sigma/Cos(Drad*(180.0-Teta-Phi));
Sigma:=sqr(Resol/2.35482);
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!         Bohr straggling:
!
!         CoefS2     = CoefStragg*Zmoy[layer n]*RoEch[n]*dx ( m)
!         Omega2Bohr = CoefS2*dx ( m)
!
!         Correction to the Bohr straggling: Omega2:
!
!         This correction is an approximation of the straggling values given by
!         W.-K. Chu, Phys. Rev. A, 13 (1976) 2057
!
!         Omega2:=Omega2Bohr* ( CoefA*sqrt(E (keV))+CoefB[layer n])
!
!~~~~~~~~~~~~
}
CoefStragg:=0.26095*sqr(Zinc);
CoefA:=0.018400518141/sqrt(Minc);
For i:=1 to NbCouches do CoefB[i]:=-0.135*Ln(Zmoy[i])+0.594237;
For i:=1 to NbCouches do CoefS2[i]:=CoefStragg*Zmoy[i]*RoEch[i]*EpTranche;
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!         Insert a background noise in the spectrum
!
!~~~~~~~~~~~~
}
PasE:=E1/NbCanalE;CoefBruit:=CoefBruit*1.5E7/sqr(PasE);Emin:=(PasE*CanalDebE)-Resol-Resol;if Emin<0.0 then Emin:=0.0;
if CoefBruit<>0.0 then for i:=CanaldebE to NbCanalE do Spectre[i]:=CoefBruit/i/i
end;
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!         Reads the stopping power data and calculates the average stopping power of each layer
!
!~~~~~~~~~~~~
}
Procedure litbufEch;
var i,j,NbLus : integer;
    Coef,Mtot : extended;
begin
TesteFile('dEdxfp_'+ParInc+'.DAT');
FillChar(dEdx,sizeof(dEdx),#0);
for n:=1 to NbCouches do
   begin
   Mtot:=0.0;
   for i:=1 to NbElemEch[n] do
      begin
      reset(f,1);for j:=0 to ZEch[i,n] do BlockRead(f,buf,520,NbLus);
      Coef:=XEch[i,n]*masses[ZEch[i,n]];Mtot:=Mtot+Coef;
      for j:=1 to 64 do dEdx[j,n]:=dEdx[j,n]+(Coef*Buf[j])
      end;
   Coef:=1.0/Mtot;for j:=1 to 64 do dEdx[j,n]:=Coef*dEdx[j,n]
   end;
close(f)
end;

{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!         The next 3 procedures are used to calculate the energy lost at each step of the simulation
!
!         Polynomial interpolation of the stopping power data
!
!         DeltaE:=AA*sqr(Espectre)+BB*Espectre+CC;
!
!~~~~~~~~~~~~
}

var x1,y1,x2,y2,x3,y3 : extended;

Procedure BorneDeb(En : extended);
var DD : extended;
begin
iE:=0;repeat Inc(iE) until (En<E[iE])or(iE=64);
iE:=iE-1;BorneE:=E[iE];
if iE=0 then
   begin
   X1:=E[0];x2:=E[1];x3:=E[2];
   Y1:=dEdx[0,n];Y2:=dEdx[1,n];Y3:=dEdx[2,n]
   end
else
   begin
   X1:=E[iE-1];x2:=E[iE];x3:=E[iE+1];
   Y1:=dEdx[iE-1,n];Y2:=dEdx[iE,n];Y3:=dEdx[iE+1,n]
   end;
dd:=(y3-y1)/(x3-x1);
AA:=(DD-((y2-y1)/(x2-x1)))/(x3-x2);
BB:=DD-(AA*(x3+x1));
CC:=Coef2*(y1-(BB*X1)-(AA*sqr(X1)));
AA:=Coef2*AA;BB:=Coef2*BB
end;

Procedure Borne(En : extended);
var DD : extended;
begin
iE:=iE-1;
if iE=-1 then
   begin
   iE:=0;BorneE:=0.0
   end
else
   begin
   BorneE:=E[iE];
   X3:=X2;X2:=X1;X1:=E[iE-1];
   Y3:=Y2;Y2:=Y1;Y1:=dEdx[iE-1,n]
   end;
dd:=(y3-y1)/(x3-x1);
AA:=(DD-((y2-y1)/(x2-x1)))/(x3-x2);
BB:=DD-(AA*(x3+x1));
CC:=Coef2*(y1-(BB*X1)-(AA*sqr(X1)));
AA:=Coef2*AA;BB:=Coef2*BB
end;

Procedure BorneDebi(En : extended);
var DDi,x1,y1,x2,y2,x3,y3 : extended;
begin
iEi:=0;repeat Inc(iEi) until (En<E[iEi])or(iEi=64);
iEi:=iEi-1;BorneEi:=E[iEi];
if iEi=0 then
   begin
   X1:=E[0];x2:=E[1];x3:=E[2];
   Y1:=dEdx[0,nmat];Y2:=dEdx[1,nmat];Y3:=dEdx[2,nmat]
   end
else
   begin
   X1:=E[iEi-1];x2:=E[iEi];x3:=E[iEi+1];
   Y1:=dEdx[iEi-1,nmat];Y2:=dEdx[iEi,nmat];Y3:=dEdx[iEi+1,nmat]
   end;
DDi:=(y3-y1)/(x3-x1);
AAi:=(DDi-((y2-y1)/(x2-x1)))/(x3-x2);
BBi:=DDi-(AAi*(x3+x1));
CCi:=y1-(BBi*X1)-(AAi*sqr(X1))
end;


{
oooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooooo
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!                                            Procedure FaitEchantillon
!
!                                        Builds the fit of the RBS spectrum
!
!~~~~~~~~~~~~
}

Procedure FaitEchantillon;
var j,kk,Nutil,Nutil2,Ntot : word;
    M1,Long,Long2,Coef,Ro2ap,Ro2ap2,Roap : extended;
    CorrectAller,CorrectRetour,CoefdE : extended;
    Valeur,S2In,S2Out,Lpos,DeltaEDirect : extended;
    Fit : array[CanalDebE..NbCanalE,1..NbElemMax] of real;
    ext,ext2 : string[3];

{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!                                            Procedure G2
!
!                    Convolution of the contribution xo to the spectrum with a Gaussian
!
!~~~~~~~~~~~~
}
procedure G2(poids,xo,sigma : extended);
var pasS,c1,c2,G1,G2 : extended;
    i1,i2,j1,j2 : integer;
begin
j1:=trunc((xo-(5.0*sigma))/PasE)+2;if j1<CanalDebE then j1:=CanaldebE;
j2:=trunc((xo+(5.0*sigma))/PasE)-1;if j2>NbCanalE then j2:=NbCanalE;
PasS:=100.0/sigma;c1:=PasS*(((j1-1)*PasE)-xo);PasS:=PasS*PasE;
i1:=trunc(c1+500.0)-500;
G1:=Gauss[i1];G1:=G1+((c1-i1)*(Gauss[i1+1]-G1));
for u:=j1 to j2 do
   begin
   c2:=c1+pasS;i2:=trunc(c2+500.0)-500;
   G2:=Gauss[i2];G2:=G2+((c2-i2)*(Gauss[i2+1]-G2));
   Fit[u,i]:=Fit[u,i]+(poids*Seff*(G2-G1));
   c1:=c2;G1:=G2
   end
end;

begin
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!                    Writes the background spectrum into 'RBS-Background.TXT' file
!
!~~~~~~~~~~~~
}
assign(fich,'RBS-Background.TXT');rewrite(fich);
for u:=CanaldebE to NbCanalE do writeln(fich,(u*PasE):1:2,' ',Spectre[u]:1:3);
close(fich);
Laller[0]:=0.0;for i:=1 to NbCouches do Laller[i]:=Laller[i-1]+(EpEch[i]*CoefAller);
Lretour[0]:=0.0;for i:=1 to NbCouches do Lretour[i]:=Lretour[i-1]+(EpEch[i]*CoefRetour);
CoefdE:=100.0*Ro2Ech[1]*EpTranche;
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!         Energy loss along the ingoing path for the first calculation step
!
!~~~~~~~~~~~~
}
n:=1;DeltaEDirect:=CoefdE*InterPoldEdx(E1);
En1:=E1-(0.5*DeltaEDirect);En12:=sqr(En1);
S2In:=0.0;nTot:=0;l:=0.0;
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!                    Main loop, calculates the contribution of layer nmat to the RBS spectrum
!
!~~~~~~~~~~~~
}
For nmat:=1 to NbCouches do
   begin
   Write('  Layer ',nmat);
   FillChar(Fit,Sizeof(Fit),#0);
   FillChar(OkElemEch,Sizeof(OkElemEch),#1);
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!         Calculations necessary for the digitization of the ingoing trajectory
!
!~~~~~~~~~~~~
}
   Long:=(Laller[nmat]-Laller[nmat-1])/EpTranche;  { physical distance to the previous interface on the ingoing path }
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!           Nutil is the number of calculation steps along the ingoing path in the current layer
!           Eptranche is the thickness of an elementary slice
!           In the calculation, the return distance to the previous interface will be Nutil x Eptranche
!           This distance is, in most cases, diffrent from the physical distance "Long"
!           just below, the program slightly modify the material density to correct this effect
!
!~~~~~~~~~~~~
}
   if Long>65535.0 then Nutil:=65535 else Nutil:=Trunc(round(Long));if Nutil=0 then Nutil:=1;
   CorrectAller:=Long/Nutil;
   Ro2ap:=Ro2Ech[nmat]*CorrectAller;
   Roap:=RoEch[nmat]*CorrectAller;
   CoefdE:=100.0*Ro2ap*EpTranche;

{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!                    Contribution of element i in layer nmat to the RBS spectrum
!
!                    Calculates once the Coefficients which are not energy dependent
!
!~~~~~~~~~~~~
}
   For i:=1 to NbElemEch[nmat] do
    For iso:=1 to niso[ZEch[i,nmat]] do
      begin
      M1:=miso[ZEch[i,nmat],iso];
     if M1<=(Minc+0.5) then  { too light }
         begin
         CoefSigRuth[i]:=0.0;CoefK[i,iso]:=0.0;F1[i]:=0.0
         end
      else
         begin

         { d Sigma/d Omega Rutherford = CoefSigRuth[element i]/sqr(E (keV)) }

         Coef:=sqrt(1.0-KM2/sqr(M1));
         CoefSigRuth[i]:=EpTranche*Roap*XEch[i,nmat]*CoefCinemat*sqr(Zech[i,nmat])*sqr(CosTeta+Coef)/Coef;
  
         { kinematic factor of isotp iso of element i = CoefK[i,iso] }

         CoefK[i,iso]:=sqr((KM1+sqrt(sqr(M1)-KM2))/(M1+Minc));
    
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!         
!         In order to take into account the partial screening of the nuclear charge by the electrons of the atom target.
!         We then apply a correction coefficient to the Rutherford cross section:
! 
!                               Sigma = F(L'Ecuyer) x Sigma(Rutherforf)
!
!         For scattering angles greater than 80° one can use the correction factor given by:
!         J. L’Ecuyer, J. A. Davies and N. Matsunami, Nucl. Instr. Meth., 160 (1979) 337
!
!         			F1(Z) (keV) = 0.049 x Z(incident) * Z(of the considered element)**4/3
! 
!         The correction coefficient is:
!
!				F(L'Ecuyer) = 1 - F1(Z)/Ecm (keV) 
!
!~~~~~~~~~~~~
}
         J:=Zech[i,nmat];if j<2 then F1[i]:=0.049*Zinc else F1[i]:=0.049*Zinc*exp(4.0*ln(J)/3.0);

         end;
      end;
   BorneDebi(En1);
   For kk:=1 to Nutil do if En1>Emin then
       begin
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!         Energy straggling along the ingoing path
!
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!         Bohr straggling:
!
!         CoefS2     = CoefStragg*Zmoy[layer n]*RoEch[n]*dx ( m)
!         Omega2Bohr = CoefS2*dx ( m)
!
!         Correction to the Bohr straggling: Omega2:
!
!         This correction is an approximation of the straggling values given by
!         W.-K. Chu, Phys. Rev. A, 13 (1976) 2057
!
!         Omega2:=Omega2Bohr* ( CoefA*sqrt(E (keV))+CoefB[layer n])
!
!~~~~~~~~~~~~
}
       S2In:=S2In+CoefS2[nmat]*CorrectAller*((CoefA*sqrt(En1))+CoefB[nmat]);
       Inc(Ntot);
       gotoxy(18,wherey);Write(ntot);

       for i:=1 to NbElemEch[nmat] do
        for iso:=1 to niso[ZEch[i,nmat]] do
          if OkElemEch[i] then
          begin
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!         Energy of an ion scattered by element i in layer nmat
!
!~~~~~~~~~~~~
}
          Espectre:=CoefK[i,iso]*En1;
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!         Calculations necessary for the digitization of the return trajectory
!
!~~~~~~~~~~~~
}
          Lpos:=l*CoefRetour/CoefAller;            { physical distance to the sample surface on the return path }
          Long2:=(Lpos-LRetour[nmat-1])/EpTranche; { physical distance to the previous interface on the return path }

{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!           Nutil2 is the number of calculation steps along the return path in the current layer
!           Eptranche is the thickness of an elementary slice
!           In the calculation, the return distance to the previous interface will be Nutil2 x Eptranche
!           This distance is, in most cases, diffrent from the physical distance "Long2"
!           just below, the program slightly modify the material density to correct this effect
!
!~~~~~~~~~~~~
}
          if Long2>65535.0 then Nutil2:=65535 else Nutil2:=Trunc(round(Long2));if Nutil2<1 then Nutil2:=1;
          CorrectRetour:=Long2/Nutil2;
          Ro2ap2:=Ro2Ech[nmat]*CorrectRetour;
          Coef2:=100.0*Ro2ap2*EpTranche;
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!         
!         In order to take into account the partial screening of the nuclear charge by the electrons of the atom target.
!         We then apply a correction coefficient to the Rutherford cross section:
! 
!                               Sigma = F(L'Ecuyer) x Sigma(Rutherforf)
!
!         For scattering angles greater than 80° one can use the correction factor given by:
!         J. L’Ecuyer, J. A. Davies and N. Matsunami, Nucl. Instr. Meth., 160 (1979) 337
!
!         			F1(Z) (keV) = 0.049 x Z(incident) * Z(of the considered element)**4/3
! 
!         The correction coefficient is:
!
!				F(L'Ecuyer) = 1 - F1(Z)/Ecm (keV) 
!
!~~~~~~~~~~~~
}
          Seff:=(1.0-(F1[i]/En1))*CoefSigRuth[i]/En12;
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!         Correction to the Bohr straggling: calculation for the current layer
!
!         Calculates the coefficient "Correctretour" used to get the straggling along the outgoing path
!
!~~~~~~~~~~~~
}
          n:=nmat;
          CorrectRetour:=CoefS2[nmat]*CorrectRetour;
          S2Out:=Nutil2*CoefB[nmat]*CorrectRetour;
          CorrectRetour:=CorrectRetour*CoefA;
          BorneDeb(Espectre);

          J:=0;
          Repeat
             Inc(J);
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!         Energy straggling along the outgoing path: calculation for the current layer
!
!~~~~~~~~~~~~
}
             S2Out:=S2Out+(CorrectRetour*sqrt(Espectre));
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!         Energy loss on the outgoing path: calculation for the current layer
!
!~~~~~~~~~~~~
}
             if Espectre<BorneE then Borne(Espectre);
             DeltaE:=AA*sqr(Espectre)+BB*Espectre+CC;
             Espectre:=Espectre-DeltaE;
             if Espectre<=Emin then J:=Nutil2
          until (J=Nutil2);
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!         Correction to the Bohr straggling: calculation for the previous layers
!
!         Calculates the coefficient "Correctretour" used to get the straggling along the outgoing path
!
!~~~~~~~~~~~~
}
          For n:=(nmat-1) downto 1 do
             begin
             Long2:=(LRetour[n]-LRetour[n-1])/EpTranche;
             if Long2>65535.0 then Nutil2:=65535 else Nutil2:=Trunc(round(Long2));if Nutil2<1 then Nutil2:=1;
             CorrectRetour:=Long2/Nutil2;
             Ro2ap2:=Ro2Ech[n]*CorrectRetour;
             Coef2:=100.0*Ro2ap2*EpTranche;
             CorrectRetour:=CoefS2[n]*CorrectRetour;
             S2Out:=S2Out+(Nutil2*CoefB[n]*CorrectRetour);
             CorrectRetour:=CorrectRetour*CoefA;
             BorneDeb(Espectre);
             J:=0;
             Repeat
                Inc(J);
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!         Energy straggling along the outgoing path: calculation for the previous layers
!
!~~~~~~~~~~~~
}
                S2Out:=S2Out+(CorrectRetour*sqrt(Espectre));
                if Espectre<BorneE then Borne(Espectre);
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!         Energy loss on the outgoing path: calculation for the previous layers
!
!~~~~~~~~~~~~
}
                DeltaE:=AA*sqr(Espectre)+BB*Espectre+CC;
                Espectre:=Espectre-DeltaE;
                if Espectre<=Emin then J:=Nutil2
             Until (J=Nutil2)

             end;
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!         Convolution with a gaussian curve
!
!~~~~~~~~~~~~
}
          G2(piso[ZEch[i,nmat],iso],Espectre,sqrt(sigma+S2In+S2Out));
          if Espectre<Emin then OkElemEch[i]:=False
          end;
       if En1<BorneEi then BorneDebi(En1);
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!         Energy loss along the ingoing path for the next calculation step
!
!~~~~~~~~~~~~
}
       DeltaEDirect:=CoefdE*(AAi*En12+BBi*En1+CCi);
       En1:=En1-DeltaEDirect;if En1<Emin then En1:=0.0;
       En12:=sqr(En1);
       l:=l+(CorrectAller*EpTranche)
       end;

{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!         Writes the subspectra and calculates the total spectrum
!
!~~~~~~~~~~~~
}
   for i:=1 to NbElemEch[nmat] do
          begin
          str(nmat,ext);while length(ext)<2 do ext:='0'+ext;
          str(i,ext2);while length(ext2)<2 do ext2:='0'+ext2;
          assign(fich,'RBS-Layer'+ext+'-Elem'+ext2+'.TXT');
          rewrite(fich);
          for u:=CanalDebE to NbCanalE do
             begin
             Valeur:=Fit[u,i];
             writeln(fich,(u*PasE):1:2,' ',Valeur:1:3);
             Spectre[u]:=Spectre[u]+Valeur
             end;
          close(fich)
          end;
   writeln
   end;
{
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!
!         Writes the RBS fit to file RBS-full-spectrum.TXT
!
!~~~~~~~~~~~~
}
for u:=CanaldebE to NbCanalE do if Spectre[u]<0.0 then Spectre[u]:=0.0;
assign(fich,'RBS-full-spectrum.TXT');rewrite(fich);
for u:=CanaldebE to NbCanalE do writeln(fich,(u*PasE):1:2,' ',Spectre[u]:1:3);
close(fich)
end;
{
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

```````````````````````````````````````````````````````````````````````````````````````````````````````````````
``````````````````````````````````OO``````OO```````OOOOO```````O`````OO``````O`````````````````````````````````
``````````````````````````````````O`O````O`O``````O`````O``````O`````O`O`````O`````````````````````````````````
``````````````````````````````````O``O``O``O`````O```````O`````O`````O``O````O`````````````````````````````````
``````````````````````````````````O```OO```O`````OOOOOOOOO`````O`````O```O```O`````````````````````````````````
``````````````````````````````````O````````O`````O```````O`````O`````O````O``O`````````````````````````````````
``````````````````````````````````O````````O`````O```````O`````O`````O`````O`O`````````````````````````````````
``````````````````````````````````O````````O`````O```````O`````O`````O``````OO`````````````````````````````````
```````````````````````````````````````````````````````````````````````````````````````````````````````````````
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
}
begin
clrscr;textcolor(14);window(1,3,80,25);
gotoxy(10,1);write('SRBS   Version ',Version);
t1:=timer;
gotoxy(1,3);Writeln('Calculation in progress :');

{ Initializes parameters and periodic table }
LitPeriodic;

{ Reads the input file }
LitFichierEntree;

{ Reads the stopping power data }
LitBufEch;

{ Generates a RBS fit }
FaitEchantillon;

t1:=timer-t1;
writeln;writeln('Run time ',t1:1:2,' sec');
writeln;writeln('Hit Enter key to exit');
window(1,1,80,25);gotoxy(1,24);
readln;
end.



