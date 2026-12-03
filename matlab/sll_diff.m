function s = sll_diff(A, region, cn)
% peak sidelobe level (dB) of a difference pattern
% cn = column index of the null (the two main lobes sit on either side of it)
A = A / max(A(:));
[~, i] = max(A(:)); [r, c] = ind2sub(size(A), i);
st = sign(c - cn); if st == 0, st = 1; end
% walk from the lobe peak away from the null to its outer null
c2 = c; while c2+st >= 1 && c2+st <= size(A, 2) && A(r, c2+st) < A(r, c2), c2 = c2 + st; end
h = abs(c2 - cn);
r1 = r; while r1 > 1 && A(r1-1, c) < A(r1, c), r1 = r1 - 1; end
r2 = r; while r2 < size(A, 1) && A(r2+1, c) < A(r2, c), r2 = r2 + 1; end
region(r1:r2, max(cn-h, 1):min(cn+h, size(A, 2))) = false;   % cut out both lobes
s = 20*log10(max(A(region)));
end
