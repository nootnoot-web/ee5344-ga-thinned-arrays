function s = sll_sum(A, region)
% peak sidelobe level (dB) of a sum pattern, only looking inside region
A = A / max(A(:));
[~, i] = max(A(:)); [r, c] = ind2sub(size(A), i);
% walk down from the peak to the first null in each direction
c1 = c; while c1 > 1 && A(r, c1-1) < A(r, c1), c1 = c1 - 1; end
c2 = c; while c2 < size(A, 2) && A(r, c2+1) < A(r, c2), c2 = c2 + 1; end
r1 = r; while r1 > 1 && A(r1-1, c) < A(r1, c), r1 = r1 - 1; end
r2 = r; while r2 < size(A, 1) && A(r2+1, c) < A(r2, c), r2 = r2 + 1; end
region(r1:r2, c1:c2) = false;   % cut out the main beam
s = 20*log10(max(A(region)));
end
