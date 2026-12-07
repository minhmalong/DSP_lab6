clear;
clc;

root = get_absolute_file_path("lab6.sce");
out = root + "figures/";

if ~isdir(out) then
    mkdir(out);
end

w = linspace(-%pi, %pi, 2401);

function X = dtft(x, n, w)
    X = matrix(x, 1, -1) * exp(-%i * matrix(n, -1, 1) * matrix(w, 1, -1));
endfunction

function spectrum(id, file, w, X, xlabel_text, label_text, out)
    f = scf(id);
    clf(f);
    f.figure_size = [1000, 700];

    p = %nan * ones(1, length(X));
    valid = find(abs(X) >= 1e-9);
    p(valid) = atan(imag(X(valid)), real(X(valid)));

    subplot(2, 1, 1);
    plot(w, abs(X));
    xgrid();
    xtitle(label_text + " - Magnitude", xlabel_text, "Magnitude");

    subplot(2, 1, 2);
    plot(w, p);
    xgrid();
    xtitle(label_text + " - Phase", xlabel_text, "Phase (rad)");

    xs2png(f, out + file + ".png");
endfunction

function stem_plot(t, v, title_text, xlabel_text, ylabel_text)
    plot2d3(matrix(t, -1, 1), matrix(v, -1, 1));
    xgrid();
    xtitle(title_text, xlabel_text, ylabel_text);
endfunction

function line_spectrum(id, file, n, x, k, c, out)
    f = scf(id);
    clf(f);
    f.figure_size = [1000, 900];

    subplot(3, 1, 1);
    stem_plot(n, x, "Periodic signal", "n", "x(n)");

    subplot(3, 1, 2);
    stem_plot(k, abs(c), "Magnitude spectrum", "k", "|c_k|");

    subplot(3, 1, 3);
    ind = find(abs(c) > 1e-9);
    stem_plot(k(ind), atan(imag(c(ind)), real(c(ind))), ...
              "Phase (nonzero coefficients)", "k", "Phase (rad)");

    xs2png(f, out + file + ".png");
endfunction


// Exercise 3

X31 = 1 ./ (1 - 0.1 * exp(-%i * w));

X32 = 1 + exp(-%i * w) + exp(-2 * %i * w) ...
      + exp(-3 * %i * w);

spectrum(1, "ex3_1", w, X31, "omega (rad/sample)", ...
         "Exercise 3.1", out);

spectrum(2, "ex3_2", w, X32, "omega (rad/sample)", ...
         "Exercise 3.2", out);


// Exercise 4

H = 1 ./ (1 + 0.1 * exp(-%i * w) + 0.2 * exp(-2 * %i * w));

spectrum(3, "ex4", w, H, "omega (rad/sample)", ...
         "Exercise 4", out);


// Exercise 5

Y = (1 + exp(-%i * w)) ./ (1 - 0.5 * exp(-%i * w));

spectrum(4, "ex5", w, Y, "omega (rad/sample)", ...
         "Exercise 5 - Y", out);


// Additional 4.1

k = -12:12;
c = -2 ./ (%pi * (4 * k.^2 - 1));

f = scf(5);
clf(f);
f.figure_size = [1000, 500];

stem_plot(k, abs(c).^2, "4.1 - Power spectral lines (A=tau=1)", ...
          "F (Hz)", "Line weight");

xs2png(f, out + "a41.png");


// Additional 4.2

F = linspace(-5, 5, 2401);

X = 1 ./ (1 + 2 * %pi * %i * F);

spectrum(6, "a42a", F, X, "F (Hz)", ...
         "4.2(a), A=a=1", out);

X = 2 ./ (1 + (2 * %pi * F).^2);

spectrum(7, "a42b", F, X, "F (Hz)", ...
         "4.2(b), A=a=1", out);


// Additional 4.3

T = ones(1, length(F));
idx = find(abs(F) > 1e-12);

T(idx) = (sin(%pi * F(idx)) ./ (%pi * F(idx))).^2;

spectrum(8, "a43", F, T, "F (Hz)", ...
         "4.3, tau=1", out);


// Additional 4.4

n = 0:5;
x = [3, 2, 1, 0, 1, 2];
k = -3:2;

c = dtft(x, n, 2 * %pi * k / 6) / 6;

line_spectrum(9, "a44", -6:11, [x, x, x], k, c, out);


// Additional 4.5

k = -3:3;
c = [1/4, 1/2, 1, 2, 1, 1/2, 1/4];

f = scf(10);
clf(f);
f.figure_size = [1000, 500];

stem_plot(k * %pi / 4, 2 * %pi * abs(c).^2, ...
          "4.5 - PSD", "omega (rad/sample)", "Impulse weight");

xs2png(f, out + "a45.png");


// Additional 4.9

n = 0:5;
x = ones(1, 6);
X = dtft(x, n, w);

spectrum(11, "a49a", w, X, "omega (rad/sample)", ...
         "4.9(a)", out);

n = -4:4;
x = 2 - n / 2;
X = dtft(x, n, w);

spectrum(12, "a49f", w, X, "omega (rad/sample)", ...
         "4.9(f)", out);

n = -2:2;
x = n;
X = dtft(x, n, w);

spectrum(13, "a49g", w, X, "omega (rad/sample)", ...
         "4.9(g)", out);


// Additional 4.11

n = -5:3;

xe = 0.5 * bool2s(abs(n + 2) == 3) ...
     + bool2s(abs(n + 2) == 1) ...
     + 2 * bool2s(n + 2 == 0);

xo = 2 * (bool2s(n == 1) - bool2s(n == -1)) ...
     - 0.5 * (bool2s(n == 3) - bool2s(n == -3));

y = xe - %i * xo;

f = scf(14);
clf(f);
f.figure_size = [1000, 700];

subplot(2, 1, 1);
stem_plot(n, real(y), "4.11 - Real part", "n", "Re y(n)");

subplot(2, 1, 2);
stem_plot(n, imag(y), "4.11 - Imaginary part", "n", "Im y(n)");

xs2png(f, out + "a411.png");
