function y = binshift_apply(x, shift_px, dim)
%BINSHIFT_APPLY Circularly shift array x by shift_px pixels along dimension dim.
% Positive shift_px moves image content towards larger indices, the same
% direction as circshift(x, +n, dim). Sub-pixel shifts are done with a linear
% phase in the Fourier domain; the frequency index runs over [-N/2, N/2)
% (for N = 100: 0..49, -50..-1), so an integer shift equals circshift up to
% rounding and a shift of a followed by -a returns x. shift_px == 0 returns x
% unchanged (no FFT round trip), so a zero shift is bit-exact.
% Used by binshift_dataSOS.m only with where = 'image' (the default of binshift_sensitivity.m is 'kspace').
% Created 2026-12-13 for the 2DVSMSI bin-shift comparison; moved into the repository 2026-12-17.
if shift_px == 0, y = x; return; end
N  = size(x, dim);
k  = [0:ceil(N/2)-1, -floor(N/2):-1];
ph = exp(-1i*2*pi*k*shift_px/N);
shp = ones(1, max(ndims(x), dim)); shp(dim) = N;
y = ifft(fft(x, [], dim) .* reshape(ph, shp), [], dim);
end
