# EXP 3B: IIR-CHEBYSHEV-FITER-DESIGN

## AIM: 

 To design an IIR Chebyshev filter  using SCILAB. 

## APPARATUS REQUIRED: 
PC installed with SCILAB. 

## PROGRAM (LPF): 
```
clc; clear; clf;

// ========================================================== // CHEBYSHEV TYPE-I DIGITAL IIR LOW PASS FILTER // BILINEAR TRANSFORMATION // T = 1 SECOND // ==========================================================

T = 1;

// ---------------------------------------------------------- // USER INPUT // ----------------------------------------------------------

Ap = input("Enter passband ripple Ap (dB): "); As = input("Enter stopband attenuation As (dB): "); Wp = input("Enter digital passband frequency Wp (rad/sample): "); Ws = input("Enter digital stopband frequency Ws (rad/sample): ");

// ---------------------------------------------------------- // CHECK INPUT // ----------------------------------------------------------

if Ap <= 0 then error("Ap must be greater than zero"); end

if As <= Ap then error("As must be greater than Ap"); end

if Wp <= 0 then error("Wp must be greater than zero"); end

if Ws <= Wp then error("Ws must be greater than Wp"); end

if Ws >= %pi then error("Ws must be less than pi rad/sample"); end

// ---------------------------------------------------------- // PREWARPING // ----------------------------------------------------------

Omega_p = (2/T) * tan(WpT/2); Omega_s = (2/T) * tan(WsT/2);

disp(" "); disp("========== PREWARPED FREQUENCIES ==========");

mprintf("Omega_p = %f rad/sec\n", Omega_p); mprintf("Omega_s = %f rad/sec\n", Omega_s);

// ---------------------------------------------------------- // CHEBYSHEV PARAMETERS // ----------------------------------------------------------

epsilon = sqrt(10^(Ap/10) - 1);

// Filter order N_real = acosh( ... sqrt((10^(As/10)-1)/(10^(Ap/10)-1)) ... ) / acosh(Omega_s/Omega_p);

N = ceil(N_real);

disp(" "); disp("========== FILTER ORDER ==========");

mprintf("Calculated order = %f\n", N_real); mprintf("Required filter order N = %d\n", N);

mprintf("Epsilon = %f\n", epsilon);

// ---------------------------------------------------------- // NORMALIZED CHEBYSHEV POLES // ----------------------------------------------------------

mu = asinh(1/epsilon)/N;

p = [];

for k = 1:N

theta = %pi*(2*k-1)/(2*N);

sigma = -sinh(mu)*sin(theta);
omega =  cosh(mu)*cos(theta);

pk = sigma + %i*omega;

p = [p pk];
end

// ---------------------------------------------------------- // SCALE POLES TO OMEGA_p // ----------------------------------------------------------

p_analog = Omega_p * p;

// ---------------------------------------------------------- // DISPLAY ANALOG POLES // ----------------------------------------------------------

disp(" "); disp("========== ANALOG POLES ==========");

for k = 1:N

mprintf("p(%d) = %f + (%f)i\n", ...
k, real(p_analog(k)), imag(p_analog(k)));
end

// ========================================================== // BILINEAR TRANSFORMATION // // z = (1 + pT/2)/(1 - pT/2) // ==========================================================

z_poles = [];

for k = 1:N

pk = p_analog(k);

zk = (1 + pk*T/2)/(1 - pk*T/2);

z_poles = [z_poles zk];
end

// ---------------------------------------------------------- // DIGITAL ZEROS // ---------------------------------------------------------- // All zeros are at z = -1

z_zeros = -ones(1,N);

// ---------------------------------------------------------- // DISPLAY DIGITAL POLES AND ZEROS // ----------------------------------------------------------

disp(" "); disp("========== DIGITAL POLES ==========");

for k = 1:N

mprintf("z(%d) = %f + (%f)i\n", ...
k, real(z_poles(k)), imag(z_poles(k)));
end

disp(" "); disp("========== DIGITAL ZEROS ==========");

for k = 1:N mprintf("zero(%d) = %f\n", k, z_zeros(k)); end

// ---------------------------------------------------------- // FORM NUMERATOR AND DENOMINATOR // ----------------------------------------------------------

num = poly(z_zeros, "z", "roots"); den = poly(z_poles, "z", "roots");

// ---------------------------------------------------------- // NORMALIZE GAIN // H(1) = 1 // ----------------------------------------------------------

num_at_1 = horner(num, 1); den_at_1 = horner(den, 1);

gain = den_at_1 / num_at_1;

num = gain * num;

// ---------------------------------------------------------- // DISPLAY TRANSFER FUNCTION // ----------------------------------------------------------

disp(" "); disp("========== DIGITAL TRANSFER FUNCTION ==========");

disp("Numerator B(z) = "); disp(num);

disp("Denominator A(z) = "); disp(den);

disp(" "); disp("Digital filter is:");

disp("H(z) = B(z) / A(z)");

// ---------------------------------------------------------- // GET COEFFICIENTS // ----------------------------------------------------------

b = coeff(num); a = coeff(den);

// Normalize denominator b = b/a(1); a = a/a(1);

disp(" "); disp("========== FILTER COEFFICIENTS ==========");

disp("b coefficients:");

for k = 1:length(b) mprintf("b(%d) = %f\n", k, b(k)); end

disp(" ");

disp("a coefficients:");

for k = 1:length(a) mprintf("a(%d) = %f\n", k, a(k)); end

// ========================================================== // FREQUENCY RESPONSE // ==========================================================

w = linspace(0,%pi,1000);

H = zeros(1,length(w));

for i = 1:length(w)

zz = exp(%i*w(i));

numerator = horner(num,zz);
denominator = horner(den,zz);

H(i) = numerator/denominator;
end

// Magnitude in dB HdB = 20*log10(abs(H) + 1d-12);

// ---------------------------------------------------------- // PLOT // ----------------------------------------------------------

scf(1);

plot(w,HdB);

xlabel("Digital Frequency (rad/sample)"); ylabel("Magnitude (dB)"); title("Chebyshev Type-I Digital IIR Low Pass Filter");

xgrid();

// Passband frequency xpoly([Wp Wp],[-80 10],"lines");

// Stopband frequency xpoly([Ws Ws],[-80 10],"lines");

legend(["Magnitude Response";"Wp";"Ws"]);
```


## PROGRAM (HPF): 
```
clc; clear; clf;

// ========================================================== // CHEBYSHEV TYPE-I DIGITAL IIR HIGH PASS FILTER // USING BILINEAR TRANSFORMATION // T = 1 SECOND // ==========================================================

T = 1;

// ---------------------------------------------------------- // USER INPUT // ----------------------------------------------------------

Ap = input("Enter passband ripple Ap (dB): "); As = input("Enter stopband attenuation As (dB): ");

Wp = input("Enter digital passband frequency Wp (rad/sample): "); Ws = input("Enter digital stopband frequency Ws (rad/sample): ");

// ---------------------------------------------------------- // INPUT CHECK // ----------------------------------------------------------

if Ap <= 0 then error("Ap must be greater than zero"); end

if As <= Ap then error("As must be greater than Ap"); end

if Ws >= Wp then error("For high pass: Ws must be less than Wp"); end

if Ws <= 0 | Wp >= %pi then error("Frequencies must satisfy 0 < Ws < Wp < pi"); end

// ---------------------------------------------------------- // PREWARPING // ----------------------------------------------------------

Omega_p = (2/T)tan(WpT/2); Omega_s = (2/T)tan(WsT/2);

disp(" "); disp("========== PREWARPED FREQUENCIES ==========");

mprintf("Omega_p = %f rad/sec\n",Omega_p); mprintf("Omega_s = %f rad/sec\n",Omega_s);

// ---------------------------------------------------------- // CHEBYSHEV PARAMETERS // ----------------------------------------------------------

epsilon = sqrt(10^(Ap/10)-1);

N_real = acosh( ... sqrt((10^(As/10)-1)/(10^(Ap/10)-1)) ) ... / acosh(Omega_p/Omega_s);

N = ceil(N_real);

disp(" "); disp("========== FILTER ORDER ==========");

mprintf("Calculated order = %f\n",N_real); mprintf("Required order N = %d\n",N);

mprintf("Epsilon = %f\n",epsilon);

// ---------------------------------------------------------- // NORMALIZED CHEBYSHEV POLES // ----------------------------------------------------------

mu = asinh(1/epsilon)/N;

p = [];

for k = 1:N

theta = %pi*(2*k-1)/(2*N);

sigma = -sinh(mu)*sin(theta);
omega =  cosh(mu)*cos(theta);

pk = sigma + %i*omega;

p = [p pk];
end

// ---------------------------------------------------------- // HIGH PASS TRANSFORMATION // // Analog LP -> HP // // s -> Omega_p / s // // New poles = Omega_p / old poles // Zero locations = 0 // ----------------------------------------------------------

p_hp = [];

for k = 1:N p_hp = [p_hp Omega_p/p(k)]; end

z_hp = zeros(1,N);

// ---------------------------------------------------------- // BILINEAR TRANSFORMATION // // z = (1 + pT/2)/(1 - pT/2) // ----------------------------------------------------------

z_poles = [];

for k = 1:N

zk = (1+p_hp(k)*T/2)/(1-p_hp(k)*T/2);

z_poles = [z_poles zk];
end

// Analog zeros at s = 0 become z = 1 z_zeros = ones(1,N);

// ---------------------------------------------------------- // FORM DIGITAL POLYNOMIALS // ----------------------------------------------------------

num = poly(z_zeros,"z","roots"); den = poly(z_poles,"z","roots");

// ---------------------------------------------------------- // NORMALIZE HIGH-PASS GAIN // H(-1) = 1 // ----------------------------------------------------------

num_at_minus1 = horner(num,-1); den_at_minus1 = horner(den,-1);

gain = den_at_minus1/num_at_minus1;

num = gain*num;

// ---------------------------------------------------------- // COEFFICIENTS // ----------------------------------------------------------

b = coeff(num); a = coeff(den);

b = b/a(1); a = a/a(1);

// ---------------------------------------------------------- // DISPLAY // ----------------------------------------------------------

disp(" "); disp("========== DIGITAL HIGH PASS FILTER ==========");

disp("Numerator B(z) = "); disp(num);

disp("Denominator A(z) = "); disp(den);

disp(" "); disp("b coefficients:");

for k = 1:length(b) mprintf("b(%d) = %f\n",k,b(k)); end

disp(" "); disp("a coefficients:");

for k = 1:length(a) mprintf("a(%d) = %f\n",k,a(k)); end

// ========================================================== // FREQUENCY RESPONSE // ==========================================================

w = linspace(0,%pi,1000);

H = zeros(1,length(w));

for i = 1:length(w)

zz = exp(%i*w(i));

H(i) = horner(num,zz)/horner(den,zz);
end

HdB = 20*log10(abs(H)+1d-12);

// ---------------------------------------------------------- // GRAPH // ----------------------------------------------------------

scf(1);

plot(w,HdB);

xlabel("Digital Frequency (rad/sample)"); ylabel("Magnitude (dB)"); title("Chebyshev Type-I Digital IIR High Pass Filter");

xgrid();

xpoly([Wp Wp],[-80 10],"lines"); xpoly([Ws Ws],[-80 10],"lines");

legend(["Magnitude Response";"Wp";"Ws"]);
```

## PROGRAM (BPF):
```
clc; clear; clf;

// ========================================================== // CHEBYSHEV TYPE-I DIGITAL IIR BAND PASS FILTER // USING BILINEAR TRANSFORMATION // T = 1 SECOND // ==========================================================

T = 1;

// ---------------------------------------------------------- // USER INPUT // ----------------------------------------------------------

Ap = input("Enter passband ripple Ap (dB): "); As = input("Enter stopband attenuation As (dB): ");

Wp1 = input("Enter lower passband frequency Wp1: "); Wp2 = input("Enter upper passband frequency Wp2: ");

Ws1 = input("Enter lower stopband frequency Ws1: "); Ws2 = input("Enter upper stopband frequency Ws2: ");

// ---------------------------------------------------------- // INPUT CHECK // ----------------------------------------------------------

if Ws1 <= 0 then error("Ws1 must be greater than zero"); end

if Ws1 >= Wp1 then error("Ws1 must be less than Wp1"); end

if Wp1 >= Wp2 then error("Wp1 must be less than Wp2"); end

if Wp2 >= Ws2 then error("Wp2 must be less than Ws2"); end

if Ws2 >= %pi then error("Ws2 must be less than pi"); end

// ---------------------------------------------------------- // PREWARPING // ----------------------------------------------------------

Omega_p1 = (2/T)tan(Wp1T/2); Omega_p2 = (2/T)tan(Wp2T/2);

Omega_s1 = (2/T)tan(Ws1T/2); Omega_s2 = (2/T)tan(Ws2T/2);

disp(" "); disp("========== PREWARPED FREQUENCIES ==========");

mprintf("Omega_p1 = %f\n",Omega_p1); mprintf("Omega_p2 = %f\n",Omega_p2); mprintf("Omega_s1 = %f\n",Omega_s1); mprintf("Omega_s2 = %f\n",Omega_s2);

// ---------------------------------------------------------- // BANDPASS PARAMETERS // ----------------------------------------------------------

B = Omega_p2-Omega_p1; Omega_0 = sqrt(Omega_p1*Omega_p2);

// Low-pass equivalent stopband frequencies Omega_LS1 = abs((Omega_s1^2-Omega_0^2)/(BOmega_s1)); Omega_LS2 = abs((Omega_s2^2-Omega_0^2)/(BOmega_s2));

Omega_LS = min(Omega_LS1,Omega_LS2);

// ---------------------------------------------------------- // CHEBYSHEV ORDER // ----------------------------------------------------------

epsilon = sqrt(10^(Ap/10)-1);

N_real = acosh( ... sqrt((10^(As/10)-1)/(10^(Ap/10)-1)) ) ... / acosh(Omega_LS);

N = ceil(N_real);

disp(" "); disp("========== FILTER PARAMETERS ==========");

mprintf("Bandwidth B = %f\n",B); mprintf("Center frequency Omega_0 = %f\n",Omega_0); mprintf("Equivalent stopband frequency = %f\n",Omega_LS);

mprintf("Calculated order = %f\n",N_real); mprintf("Required low-pass order = %d\n",N);

mprintf("Digital band-pass order = %d\n",2*N);

mprintf("Epsilon = %f\n",epsilon);

// ---------------------------------------------------------- // NORMALIZED CHEBYSHEV POLES // ----------------------------------------------------------

mu = asinh(1/epsilon)/N;

p = [];

for k = 1:N

theta = %pi*(2*k-1)/(2*N);

sigma = -sinh(mu)*sin(theta);
omega =  cosh(mu)*cos(theta);

pk = sigma + %i*omega;

p = [p pk];
end

// ---------------------------------------------------------- // BANDPASS POLES // // s_lp = (s^2 + Omega_0^2)/(Bs) // // For each normalized pole p: // // s^2 - Bp*s + Omega_0^2 = 0 // ----------------------------------------------------------

p_bp = [];

for k = 1:N

pk = p(k);

A = 1;
BB = -B*pk;
C = Omega_0^2;

root1 = (-BB + sqrt(BB^2-4*A*C))/(2*A);
root2 = (-BB - sqrt(BB^2-4*A*C))/(2*A);

p_bp = [p_bp root1 root2];
end

N2 = length(p_bp);

// ---------------------------------------------------------- // BANDPASS ANALOG ZEROS // ----------------------------------------------------------

z_bp = [];

for k = 1:N z_bp = [z_bp 0]; z_bp = [z_bp 0]; end

// ---------------------------------------------------------- // BILINEAR TRANSFORMATION // ----------------------------------------------------------

z_poles = [];

for k = 1:N2

zk = (1+p_bp(k)*T/2)/(1-p_bp(k)*T/2);

z_poles = [z_poles zk];
end

// Analog zeros at s=0 and s=infinity // become z=1 and z=-1

z_zeros = [];

for k = 1:N z_zeros = [z_zeros 1]; z_zeros = [z_zeros -1]; end

// ---------------------------------------------------------- // FORM POLYNOMIALS // ----------------------------------------------------------

num = poly(z_zeros,"z","roots"); den = poly(z_poles,"z","roots");

// ---------------------------------------------------------- // NORMALIZE AT CENTER FREQUENCY // ----------------------------------------------------------

W0 = 2atan(Omega_0T/2);

zz0 = exp(%i*W0);

num_at_center = horner(num,zz0); den_at_center = horner(den,zz0);

gain = 1/abs(num_at_center/den_at_center);

num = gain*num;

// ---------------------------------------------------------- // COEFFICIENTS // ----------------------------------------------------------

b = coeff(num); a = coeff(den);

b = b/a(1); a = a/a(1);

// ---------------------------------------------------------- // DISPLAY COEFFICIENTS // ----------------------------------------------------------

disp(" "); disp("========== DIGITAL BAND PASS FILTER ==========");

disp("b coefficients:");

for k = 1:length(b) mprintf("b(%d) = %f\n",k,b(k)); end

disp(" ");

disp("a coefficients:");

for k = 1:length(a) mprintf("a(%d) = %f\n",k,a(k)); end

// ========================================================== // FREQUENCY RESPONSE // ==========================================================

w = linspace(0,%pi,1500);

H = zeros(1,length(w));

for i = 1:length(w)

zz = exp(%i*w(i));

H(i) = horner(num,zz)/horner(den,zz);
end

HdB = 20*log10(abs(H)+1d-12);

// ---------------------------------------------------------- // GRAPH // ----------------------------------------------------------

scf(1);

plot(w,HdB);

xlabel("Digital Frequency (rad/sample)"); ylabel("Magnitude (dB)"); title("Chebyshev Type-I Digital IIR Band Pass Filter");

xgrid();

xpoly([Ws1 Ws1],[-80 10],"lines"); xpoly([Wp1 Wp1],[-80 10],"lines"); xpoly([Wp2 Wp2],[-80 10],"lines"); xpoly([Ws2 Ws2],[-80 10],"lines");

legend(["Magnitude Response";"Ws1";"Wp1";"Wp2";"Ws2"]);
```


## PROGRAM (BSF): 
```
clc; clear; clf;

// ========================================================== // CHEBYSHEV TYPE-I DIGITAL IIR BAND STOP FILTER // USING BILINEAR TRANSFORMATION // T = 1 SECOND // ==========================================================

T = 1;

// ---------------------------------------------------------- // USER INPUT // ----------------------------------------------------------

Ap = input("Enter passband ripple Ap (dB): "); As = input("Enter stopband attenuation As (dB): ");

Wp1 = input("Enter lower passband frequency Wp1: "); Wp2 = input("Enter upper passband frequency Wp2: ");

Ws1 = input("Enter lower stopband frequency Ws1: "); Ws2 = input("Enter upper stopband frequency Ws2: ");

// ---------------------------------------------------------- // INPUT CHECK // ----------------------------------------------------------

if Wp1 <= 0 then error("Wp1 must be greater than zero"); end

if Wp1 >= Ws1 then error("Wp1 must be less than Ws1"); end

if Ws1 >= Ws2 then error("Ws1 must be less than Ws2"); end

if Ws2 >= Wp2 then error("Ws2 must be less than Wp2"); end

if Wp2 >= %pi then error("Wp2 must be less than pi"); end

// ---------------------------------------------------------- // PREWARPING // ----------------------------------------------------------

Omega_p1 = (2/T)tan(Wp1T/2); Omega_p2 = (2/T)tan(Wp2T/2);

Omega_s1 = (2/T)tan(Ws1T/2); Omega_s2 = (2/T)tan(Ws2T/2);

disp(" "); disp("========== PREWARPED FREQUENCIES ==========");

mprintf("Omega_p1 = %f\n",Omega_p1); mprintf("Omega_p2 = %f\n",Omega_p2); mprintf("Omega_s1 = %f\n",Omega_s1); mprintf("Omega_s2 = %f\n",Omega_s2);

// ---------------------------------------------------------- // BAND STOP PARAMETERS // ----------------------------------------------------------

B = Omega_p2-Omega_p1; Omega_0 = sqrt(Omega_p1*Omega_p2);

// Low-pass equivalent stopband frequencies Omega_LS1 = abs((BOmega_s1)/(Omega_0^2-Omega_s1^2)); Omega_LS2 = abs((BOmega_s2)/(Omega_0^2-Omega_s2^2));

Omega_LS = min(Omega_LS1,Omega_LS2);

// ---------------------------------------------------------- // CHEBYSHEV ORDER // ----------------------------------------------------------

epsilon = sqrt(10^(Ap/10)-1);

N_real = acosh( ... sqrt((10^(As/10)-1)/(10^(Ap/10)-1)) ) ... / acosh(Omega_LS);

N = ceil(N_real);

disp(" "); disp("========== FILTER PARAMETERS ==========");

mprintf("Bandwidth B = %f\n",B); mprintf("Center frequency Omega_0 = %f\n",Omega_0);

mprintf("Equivalent stopband frequency = %f\n",Omega_LS);

mprintf("Calculated order = %f\n",N_real); mprintf("Required low-pass order = %d\n",N);

mprintf("Digital band-stop order = %d\n",2*N);

mprintf("Epsilon = %f\n",epsilon);

// ---------------------------------------------------------- // NORMALIZED CHEBYSHEV POLES // ----------------------------------------------------------

mu = asinh(1/epsilon)/N;

p = [];

for k = 1:N

theta = %pi*(2*k-1)/(2*N);

sigma = -sinh(mu)*sin(theta);
omega =  cosh(mu)*cos(theta);

pk = sigma + %i*omega;

p = [p pk];
end

// ---------------------------------------------------------- // BAND-STOP POLES // // s_lp = Bs/(s^2 + Omega_0^2) // // Equation: // ps^2 - Bs + pOmega_0^2 = 0 // ----------------------------------------------------------

p_bs = [];

for k = 1:N

pk = p(k);

A = pk;
BB = -B;
C = pk*Omega_0^2;

root1 = (-BB + sqrt(BB^2-4*A*C))/(2*A);
root2 = (-BB - sqrt(BB^2-4*A*C))/(2*A);

p_bs = [p_bs root1 root2];
end

N2 = length(p_bs);

// ---------------------------------------------------------- // BAND-STOP ANALOG ZEROS // // s = +/- j*Omega_0 // ----------------------------------------------------------

z_bs = [];

for k = 1:N

z_bs = [z_bs %i*Omega_0];
z_bs = [z_bs -%i*Omega_0];
end

// ---------------------------------------------------------- // BILINEAR TRANSFORMATION // ----------------------------------------------------------

z_poles = [];

for k = 1:N2

zk = (1+p_bs(k)*T/2)/(1-p_bs(k)*T/2);

z_poles = [z_poles zk];
end

// ---------------------------------------------------------- // DIGITAL ZEROS // ----------------------------------------------------------

z_zeros = [];

for k = 1:N

zk1 = (1+(%i*Omega_0)*T/2) / ...
      (1-(%i*Omega_0)*T/2);

zk2 = (1+(-%i*Omega_0)*T/2) / ...
      (1-(-%i*Omega_0)*T/2);

z_zeros = [z_zeros zk1 zk2];
end

// ---------------------------------------------------------- // FORM POLYNOMIALS // ----------------------------------------------------------

num = poly(z_zeros,"z","roots"); den = poly(z_poles,"z","roots");

// ---------------------------------------------------------- // NORMALIZE DC GAIN // H(0) = 1 // ----------------------------------------------------------

num_at_1 = horner(num,1); den_at_1 = horner(den,1);

gain = den_at_1/num_at_1;

num = gain*num;

// ---------------------------------------------------------- // COEFFICIENTS // ----------------------------------------------------------

b = coeff(num); a = coeff(den);

b = b/a(1); a = a/a(1);

// ---------------------------------------------------------- // DISPLAY // ----------------------------------------------------------

disp(" "); disp("========== DIGITAL BAND STOP FILTER ==========");

disp("b coefficients:");

for k = 1:length(b) mprintf("b(%d) = %f\n",k,b(k)); end

disp(" ");

disp("a coefficients:");

for k = 1:length(a) mprintf("a(%d) = %f\n",k,a(k)); end

// ========================================================== // FREQUENCY RESPONSE // ==========================================================

w = linspace(0,%pi,1500);

H = zeros(1,length(w));

for i = 1:length(w)

zz = exp(%i*w(i));

H(i) = horner(num,zz)/horner(den,zz);
end

HdB = 20*log10(abs(H)+1d-12);

// ---------------------------------------------------------- // GRAPH // ----------------------------------------------------------

scf(1);

plot(w,HdB);

xlabel("Digital Frequency (rad/sample)"); ylabel("Magnitude (dB)"); title("Chebyshev Type-I Digital IIR Band Stop Filter");

xgrid();

xpoly([Wp1 Wp1],[-80 10],"lines"); xpoly([Ws1 Ws1],[-80 10],"lines"); xpoly([Ws2 Ws2],[-80 10],"lines"); xpoly([Wp2 Wp2],[-80 10],"lines");

legend(["Magnitude Response";"Wp1";"Ws1";"Ws2";"Wp2"]);
```


## OUTPUT (LPF) : 
<img width="1016" height="485" alt="Screenshot 2026-12-08 184509" src="https://github.com/user-attachments/assets/ea6f971b-6cc6-43ca-94dc-c46f0c0463de" />


## OUTPUT (HPF) : 
<img width="990" height="482" alt="Screenshot 2026-12-08 184601" src="https://github.com/user-attachments/assets/3bba7945-fd1a-47e4-bb43-60babb8ff3b5" />

## OUTPUT (BPF) : 

<img width="1065" height="520" alt="Screenshot 2026-12-08 184640" src="https://github.com/user-attachments/assets/7ad47a0b-37aa-4c47-8598-976c4ec094bf" />

## OUTPUT (BSF) : 
<img width="1072" height="526" alt="Screenshot 2026-12-08 184722" src="https://github.com/user-attachments/assets/de57265e-be07-4bb9-9342-9593056f341c" />


## RESULT: 
Thus, a design an IIR Chebyshev filter using SCILAB is successfully verified.
