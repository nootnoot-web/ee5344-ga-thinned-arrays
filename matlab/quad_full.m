function F = quad_full(q, nr, nc)
% bits for one quadrant -> full symmetric on/off matrix (2nr x 2nc)
Q = reshape(logical(q), nr, nc);   % Q(1,1) is the element right next to the center
F = [rot90(Q, 2) flipud(Q); fliplr(Q) Q];
end
