function [A, u] = af_fft(W, M)
% |AF| on an M x M uv grid from a 2D FFT of the weights (d = lambda/2)
% rows of W go with y (v), columns go with x (u)
A = abs(fftshift(fft2(conj(W), M, M)));   % conj so +u comes out on the right side
u = (-M/2:M/2-1) * 2/M;                    % u = v = -1 ... 1
end
