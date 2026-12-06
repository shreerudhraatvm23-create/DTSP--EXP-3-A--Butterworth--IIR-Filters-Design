# EXP 3 : IIR-BUTTERWORTH-FITER-DESIGN

## AIM: 

 To design an IIR Butterworth filter  using SCILAB. 

## APPARATUS REQUIRED: 
PC installed with SCILAB. 

## PROGRAM (LPF): 

clc;

clear;

close;

// ---- Fixed Specifications ----

wp = %pi/4;      // Passband frequency (rad/sample)

ws = %pi/2;      // Stopband frequency (rad/sample)

alphap = 1;      // Passband attenuation (dB)

alphas = 15;     // Stopband attenuation (dB)

T = 1;           // Sampling time


// ---- Prewarping ----

omegap = (2/T)*tan(wp/2);

omegas = (2/T)*tan(ws/2);

// ---- Filter Order ----

N = log10((10^(0.1*alphas)-1)/(10^(0.1*alphap)-1)) / (2*log10(omegas/omegap));

N = ceil(N);

// ---- Cutoff Frequency ----

omegac = omegap / ((10^(0.1*alphap)-1)^(1/(2*N)));

// ---- Analog Filter ----

hs = analpf(N, 'butt', [0,0], omegac);

// ---- Bilinear Transformation ----

z = poly(0, 'z');

Hz = horner(hs, (2/T)*((z-1)/(z+1)));

// ---- Frequency Response ----

HW = frmag(Hz, 512);

w = 0:%pi/511:%pi;


// ---- Plot ----

plot(w/%pi, abs(HW));

xlabel('Normalized Frequency (×π rad/sample)');

ylabel('Magnitude');

title('Butterworth IIR LPF Frequency Response');

// ---- Display Key Results ----

disp("Filter Order N = "), disp(N);

disp("Cutoff Frequency omegac = "), disp(omegac);

disp("Digital Transfer Function H(z) = "), disp(Hz);



## PROGRAM (HPF): 

clc;

clear;

close;

// ---- Fixed Specifications ----

wp = %pi/4;      // Passband frequency (rad/sample)

ws = %pi/2;      // Stopband frequency (rad/sample)

alphap = 1;      // Passband attenuation (dB)

alphas = 15;     // Stopband attenuation (dB)

T = 1;           // Sampling time

// ---- Prewarping ----

omegap = (2/T)*tan(wp/2);

omegas = (2/T)*tan(ws/2);

// ---- Filter Order ----

N = log10((10^(0.1*alphas)-1)/(10^(0.1*alphap)-1)) / (2*log10(omegas/omegap));

N = ceil(N);


// ---- Cutoff Frequency ----

omegac = omegap / ((10^(0.1*alphap)-1)^(1/(2*N)));

// ---- Analog Filter ----

hs = analpf(N, 'butt', [0,0], omegac);

// ---- Bilinear Transformation ----

z = poly(0, 'z');

Hz = horner(hs, (2/T)*((z-1)/(z+1)));

// ---- Frequency Response ----

HW = frmag(Hz, 512);

w = 0:%pi/511:%pi;


// ---- Plot ----

plot(w/%pi, abs(HW));

xlabel('Normalized Frequency (×π rad/sample)');

ylabel('Magnitude');

title('Butterworth IIR LPF Frequency Response');

// ---- Display Key Results ----

disp("Filter Order N = "), disp(N);

disp("Cutoff Frequency omegac = "), disp(omegac);

disp("Digital Transfer Function H(z) = "), disp(Hz);

## PROGRAM (BPF):

clc;

clear;

close;


// ---- Specifications ----

wp = %pi/2;      // Passband (HIGH)

ws = %pi/4;      // Stopband (LOW)

alphap = 1;      // Passband attenuation (dB)

alphas = 15;     // Stopband attenuation (dB)

T = 1;


// ---- Prewarping ----

omegap = (2/T)*tan(wp/2);

omegas = (2/T)*tan(ws/2);

// ---- Filter Order ----

N = log10((10^(0.1*alphas)-1)/(10^(0.1*alphap)-1)) / (2*log10(omegap/omegas));

N = ceil(N);

// ---- Cutoff Frequency ----

omegac = omegap / ((10^(0.1*alphap)-1)^(1/(2*N)));

// ---- Analog LPF Prototype ----

hs = analpf(N, 'butt', [0,0], 1);   // normalized LPF

// ---- LPF → HPF Transformation (IMPORTANT FIX) ----

s = poly(0, 's');

hs_hp = horner(hs, omegac ./ s);   // s → wc/s

// ---- Bilinear Transformation ----

z = poly(0, 'z');

Hz = horner(hs_hp, (2/T)*((z-1)/(z+1)));

// ---- Frequency Response ----

HW = frmag(Hz, 512);

w = 0:%pi/511:%pi;

// ---- Plot ----

plot(w/%pi, abs(HW));

xlabel('Normalized Frequency (×π rad/sample)');

ylabel('Magnitude');

title('Butterworth IIR HPF Frequency Response');

// ---- Display ----

disp("Filter Order N = "), disp(N);

disp("Cutoff Frequency omegac = "), disp(omegac);

disp("H(z) = "), disp(Hz);


## PROGRAM (BSF):

clc;

clear;

close;

// ---- Specifications ----

wp1 = %pi/4;        // Lower Passband frequency

ws1 = 3*%pi/8;      // Lower Stopband frequency

ws2 = 5*%pi/8;      // Upper Stopband frequency

wp2 = 3*%pi/4;      // Upper Passband frequency

alphap = 1;         // Passband attenuation (dB)

alphas = 15;        // Stopband attenuation (dB)

T = 1;

// ---- Prewarping ----

omegap1 = (2/T)*tan(wp1/2);

omegas1 = (2/T)*tan(ws1/2);

omegas2 = (2/T)*tan(ws2/2);

omegap2 = (2/T)*tan(wp2/2);

// ---- Band-Stop Parameters ----

B = omegas2 - omegas1;

omegac = sqrt(omegas1*omegas2);

// ---- Stopband Transformation ----

Omega_s1 = abs(B*omegas1/(omegas1^2 - omegac^2));

Omega_s2 = abs(B*omegas2/(omegas2^2 - omegac^2));

// ---- Passband Transformation ----

Omega_p1 = abs(B*omegap1/(omegap1^2 - omegac^2));

Omega_p2 = abs(B*omegap2/(omegap2^2 - omegac^2));

// ---- Select Critical Frequencies ----

Omega_p = min(Omega_p1, Omega_p2);

Omega_s = min(Omega_s1, Omega_s2);

// ---- Filter Order ----

N = log10((10^(0.1*alphas)-1)/(10^(0.1*alphap)-1)) ...

    / (2*log10(Omega_s/Omega_p));

N = ceil(N);

// ---- Normalized Digital Band-Stop Filter ----

// Scilab iir() uses normalized frequency:

// 0 < f < 0.5

f1 = ws1/(2*%pi);

f2 = ws2/(2*%pi);

// ---- Butterworth Band-Stop IIR Filter ----

Hz = iir(N, 'sb', 'butt', [f1 f2], [0 0]);

// ---- Frequency Response ----

[HW, fr] = frmag(Hz, 512);

// ---- Plot ----

plot(fr*2, abs(HW));


xlabel('Normalized Frequency (×π rad/sample)');

ylabel('Magnitude');

title('Butterworth IIR Band-Stop Filter Frequency Response');

xgrid();

// ---- Display ----

disp("Filter Order N = "), disp(N);

disp("Lower Passband Frequency wp1 = "), disp(wp1);

disp("Lower Stopband Frequency ws1 = "), disp(ws1);

disp("Upper Stopband Frequency ws2 = "), disp(ws2);

disp("Upper Passband Frequency wp2 = "), disp(wp2);

disp("Bandwidth B = "), disp(B);

disp("Center Frequency = "), disp(omegac);

disp("H(z) = "), disp(Hz);


## OUTPUT (LPF) : 

<img width="1899" height="1011" alt="image" src="https://github.com/user-attachments/assets/4ec3235b-afc3-4216-abb5-1dedb654b298" />


## OUTPUT (HPF) :

<img width="1908" height="1014" alt="image" src="https://github.com/user-attachments/assets/94e12f53-78e5-4466-af32-1c600a489efd" />


## OUTPUT (BPF) : 

<img width="1908" height="1006" alt="image" src="https://github.com/user-attachments/assets/f254720a-c4ac-4eda-893b-f3c32bf9475e" />


## OUTPUT (BSF) : 

<img width="1895" height="1009" alt="image" src="https://github.com/user-attachments/assets/e9bcd48c-58c5-4ae7-86c3-4658c397bc1c" />


## RESULT: 

 Hence , The IIR Butterworth filter using SCILAB is executed and output is verified 
