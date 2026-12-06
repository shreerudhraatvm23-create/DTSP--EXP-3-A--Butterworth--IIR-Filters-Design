# EXP 3 : IIR-BUTTERWORTH-FITER-DESIGN

## AIM: 

 To design an IIR Butterworth filter  using SCILAB. 

## APPARATUS REQUIRED: 
PC installed with SCILAB. 

## PROGRAM (LPF): 
~~~
clc;
clear;
close;

// Given specifications
T = 1;
wp = 0.35*%pi;
ws = 0.7*%pi;
Ap = 0.9;
As = 0.275;

// STEP 1: Calculate filter order
N = ceil(log((1/As^2-1)/(1/Ap^2-1)) / ...
(2*log(ws/wp)));

disp(N,"Filter order");

// STEP 2: Calculate analog cutoff frequency
Oc = wp / ((1/Ap^2-1)^(1/(2*N)));

disp(Oc,"Analog cutoff frequency");

// STEP 3: Odd order Butterworth transfer function

// Since N = 3, (N-1)/2 = 1
b1 = 2*sin(%pi/(2*N));

disp(b1,"b1 value");

// H(s) = Oc/(s+Oc) *
//        Oc^2/(s^2+b1*Oc*s+Oc^2)

// STEP 4: Calculate analog poles

p = zeros(1,N);

for k = 1:N
    theta = %pi/2 + (2*k-1)*%pi/(2*N);
    p(k) = Oc*exp(%i*theta);
end

disp(p,"Analog poles");

// STEP 5: Calculate residues

r = zeros(1,N);

for k = 1:N
    d = 1;

    for m = 1:N
        if m <> k then
            d = d*(p(k)-p(m));
        end
    end

    r(k) = Oc^N/d;
end

disp(r,"Residues");

// STEP 6: Impulse invariant transformation

q = exp(p*T);

// Polynomial multiplication function
function c = pmul(a,b)

    c = zeros(1,length(a)+length(b)-1);

    for i = 1:length(a)
        for j = 1:length(b)
            c(i+j-1) = c(i+j-1)+a(i)*b(j);
        end
    end

endfunction

// Denominator coefficients
a = 1;

for k = 1:N
    a = pmul(a,[1 -q(k)]);
end

// Numerator coefficients
num = zeros(1,N);

for k = 1:N

    temp = 1;

    for m = 1:N
        if m <> k then
            temp = pmul(temp,[1 -q(m)]);
        end
    end

    num = num + T*r(k)*temp;

end

// Convert into real coefficients
a = real(a);
num = real(num);

// Normalize
num = num/a(1);
a = a/a(1);

disp(num,"Numerator coefficients");
disp(a,"Denominator coefficients");

// STEP 7: Frequency response

w = 0:0.01:%pi;

H = zeros(1,length(w));

for i = 1:length(w)

    z = exp(-%i*w(i));

    n = 0;
    d = 0;

    for k = 1:length(num)
        n = n+num(k)*z^(k-1);
    end

    for k = 1:length(a)
        d = d+a(k)*z^(k-1);
    end

    H(i) = n/d;

end

// STEP 8: Plot frequency response

figure();

plot(w/%pi,abs(H));

xlabel("Normalized Frequency (w/pi)");
ylabel("Magnitude");
title("Butterworth IIR Low Pass Filter");
xgrid();

// STEP 9: Direct Form coefficients

disp("Direct Form I and II coefficients");

disp(num,"b coefficients");
disp(a,"a coefficients");
;

~~~
## PROGRAM (HPF) :
~~~

clc;
clear;
close;

// HIGH PASS BUTTERWORTH FILTER
// TWO TRANSFORMATION METHODS

N = 2;
fc = 1000;
Fs = 10000;
T = 1/Fs;

f = 0:10:5000;
w = 2*%pi*f/Fs;
z = exp(-%i*w);

// ==================================
// 1. BILINEAR TRANSFORMATION
// ==================================

wc = 2*Fs*tan(%pi*fc/Fs);
K = 2*Fs;

d0 = K^2 + sqrt(2)*wc*K + wc^2;
d1 = -2*K^2 + 2*wc^2;
d2 = K^2 - sqrt(2)*wc*K + wc^2;

b0 = K^2/d0;
b1 = -2*K^2/d0;
b2 = K^2/d0;

a1 = d1/d0;
a2 = d2/d0;

H1 = (b0+b1*z+b2*z.^2)./(1+a1*z+a2*z.^2);

M1 = 20*log10(abs(H1)+0.000001);

disp("BILINEAR TRANSFORMATION");
disp([b0 b1 b2],"Numerator coefficients");
disp([1 a1 a2],"Denominator coefficients");

scf(1);
plot(f,M1);
xtitle("Bilinear Transformation","Frequency (Hz)","Magnitude (dB)");
xgrid();

// ==================================
// 2. IMPULSE INVARIANT TRANSFORMATION
// ==================================

// Analog high pass Butterworth poles

wc2 = 2*%pi*fc;

p1 = -wc2/sqrt(2)+%i*wc2/sqrt(2);
p2 = conj(p1);

// Residues of strictly proper part

A1 = -(sqrt(2)*wc2*p1+wc2^2)/(p1-p2);
A2 = conj(A1);

// Digital poles

q1 = exp(p1*T);
q2 = conj(q1);

// Denominator coefficients

c1 = -real(q1+q2);
c2 = real(q1*q2);

// Numerator coefficients
// Include direct-feedthrough term

g0 = 1+T*real(A1+A2);
g1 = c1-T*real(A1*q2+A2*q1);
g2 = c2;

// Frequency response

H2 = (g0+g1*z+g2*z.^2)./(1+c1*z+c2*z.^2);

M2 = 20*log10(abs(H2)+0.000001);

disp("IMPULSE INVARIANT TRANSFORMATION");
disp([g0 g1 g2],"Numerator coefficients");
disp([1 c1 c2],"Denominator coefficients");

scf(2);
plot(f,M2);
xtitle("Impulse Invariant Transformation","Frequency (Hz)","Magnitude (dB)");
xgrid();

disp("PROGRAM COMPLETED");

~~~

## PROGRAM (BPF) :
~~~
clc;
clear;
close;

// BUTTERWORTH BAND PASS FILTER

N = 2;
f1 = 500;
f2 = 2000;
Fs = 20000;
T = 1/Fs;

f = 0:5:10000;
w = 2*%pi*f/Fs;

// =====================================
// 1. BILINEAR TRANSFORMATION METHOD
// =====================================

// Prewarping
W1 = 2*Fs*tan(%pi*f1/Fs);
W2 = 2*Fs*tan(%pi*f2/Fs);

B = W2-W1;
W0 = sqrt(W1*W2);

// Analog frequency mapping
s = %i*2*Fs*tan(%pi*f/Fs);

// Analog Butterworth bandpass response
D = s.^4 + sqrt(2)*B*s.^3 ...
    + (2*W0^2+B^2)*s.^2 ...
    + sqrt(2)*B*W0^2*s + W0^4;

H1 = (B^2*s.^2)./D;

// Magnitude response
M1 = 20*log10(abs(H1)+0.000001);

// Display
disp("BILINEAR TRANSFORMATION");
disp(B,"Bandwidth");
disp(W0,"Center Frequency");

// Plot
scf(1);
clf();
plot(f,M1);
xtitle("Butterworth BPF - Bilinear Transformation","Frequency (Hz)","Magnitude (dB)");
xgrid();

// =====================================
// 2. IMPULSE INVARIANT METHOD
// =====================================

// Analog filter specifications
B2 = 2*%pi*(f2-f1);
W02 = 2*%pi*sqrt(f1*f2);

// Analog transfer function
s = poly(0,"s");

D2 = s^4 + sqrt(2)*B2*s^3 ...
    + (2*W02^2+B2^2)*s^2 ...
    + sqrt(2)*B2*W02^2*s + W02^4;

Num = B2^2*s^2;

// Find analog poles
p = roots(D2);

// Derivative of denominator
Dp = derivat(D2);

// Calculate residues
R = zeros(4,1);

for k = 1:4
    R(k) = horner(Num,p(k))/horner(Dp,p(k));
end

// Digital poles
q = exp(p*T);

// Frequency response
H2 = zeros(1,length(f));

for k = 1:length(f)
    for j = 1:4
        H2(k) = H2(k) + ...
        T*R(j)/(1-q(j)*exp(-%i*w(k)));
    end
end

// Magnitude response
M2 = 20*log10(abs(H2)+0.000001);

// Display
disp("IMPULSE INVARIANT TRANSFORMATION");
disp(R,"Residues");
disp(q,"Digital poles");

// Plot
scf(2);
clf();
plot(f,M2);
xtitle("Butterworth BPF - Impulse Invariant Transformation","Frequency (Hz)","Magnitude (dB)");
xgrid();

disp("BOTH FILTER DESIGNS COMPLETED");
~~~

## PROGRAM (BSP) :
~~~
clc;
clear;
close;

// BUTTERWORTH BAND STOP FILTER
// BILINEAR AND IMPULSE INVARIANT TRANSFORMATION

N = 2;
f1 = 500;
f2 = 2000;
Fs = 1000000;
T = 1/Fs;

f = 0:5:10000;
w = 2*%pi*f/Fs;

// ========================================
// 1. BILINEAR TRANSFORMATION METHOD
// ========================================

// Prewarping
W1 = 2*Fs*tan(%pi*f1/Fs);
W2 = 2*Fs*tan(%pi*f2/Fs);

B = W2-W1;
W0 = sqrt(W1*W2);

// Analog frequency mapping
s1 = %i*2*Fs*tan(%pi*f/Fs);

// Band Stop Butterworth transfer function
P = s1.^2 + W0^2;

D1 = P.^2 + sqrt(2)*B*s1.*P + B^2*s1.^2;

H1 = P.^2 ./ D1;

// Magnitude response
M1 = 20*log10(abs(H1)+0.000001);

// Display
disp("BILINEAR TRANSFORMATION");
disp(B,"Bandwidth");
disp(W0,"Center frequency");

// Plot graph
scf(1);
clf();
plot(f,M1);

a = gca();
a.auto_clear = "off";
a.data_bounds = [0 -80; 10000 5];

// Lower and upper cutoff frequencies
plot([500 500],[-80 5],"r");
plot([2000 2000],[-80 5],"r");

// Center frequency
plot([1000 1000],[-80 5],"g");

// -3 dB reference line
plot([0 10000],[-3 -3],"k");

a.auto_clear = "on";

xtitle("Butterworth BSF - Bilinear Transformation","Frequency (Hz)","Magnitude (dB)");
xgrid();

// ========================================
// 2. IMPULSE INVARIANT TRANSFORMATION
// ========================================

// Analog filter specifications
B2 = 2*%pi*(f2-f1);
W02 = 2*%pi*sqrt(f1*f2);

// Analog transfer function
s = poly(0,"s");

P2 = s^2 + W02^2;

D2 = P2^2 + sqrt(2)*B2*s*P2 + B2^2*s^2;

Num2 = P2^2;

// Remove direct feedthrough term
Num3 = Num2-D2;

// Find analog poles
p = roots(D2);

// Derivative of denominator
Dp = derivat(D2);

// Calculate residues
R = zeros(4,1);

for k = 1:4
    R(k) = horner(Num3,p(k))/horner(Dp,p(k));
end

// Digital poles
q = exp(p*T);

// Frequency response
H2 = ones(1,length(f));

for k = 1:length(f)
    for j = 1:4
        H2(k) = H2(k) + ...
        T*R(j)/(1-q(j)*exp(-%i*w(k)));
    end
end

// Magnitude response
M2 = 20*log10(abs(H2)+0.000001);

// Display
disp("IMPULSE INVARIANT TRANSFORMATION");
disp(R,"Residues");
disp(q,"Digital poles");

// Plot graph
scf(2);
clf();
plot(f,M2);

a = gca();
a.auto_clear = "off";
a.data_bounds = [0 -80; 10000 5];

// Lower and upper cutoff frequencies
plot([500 500],[-80 5],"r");
plot([2000 2000],[-80 5],"r");

// Center frequency
plot([1000 1000],[-80 5],"g");

// -3 dB reference line
plot([0 10000],[-3 -3],"k");

a.auto_clear = "on";

xtitle("Butterworth BSF - Impulse Invariant Transformation","Frequency (Hz)","Magnitude (dB)");
xgrid();

disp("BOTH FILTER DESIGNS COMPLETED");
~~~
## OUTPUT (LPF) : 

<img width="736" height="557" alt="image" src="https://github.com/user-attachments/assets/7750d29f-4820-4e38-8bc2-8504bb1d51bd" />


## OUTPUT (HPF) :

<img width="1487" height="542" alt="image" src="https://github.com/user-attachments/assets/5fe0ce46-0485-4dae-a859-e92bdf0f038d" />

## OUTPUT (BPF) : 

<img width="1482" height="562" alt="image" src="https://github.com/user-attachments/assets/981955f8-7165-4c52-bacc-75caba58a714" />

## OUTPUT (BSF) : 

<img width="1466" height="572" alt="image" src="https://github.com/user-attachments/assets/3c65a398-9664-4223-86d2-329e0beec818" />

## RESULT: 

 Hence , The IIR Butterworth filter using SCILAB is executed and output is verified 
