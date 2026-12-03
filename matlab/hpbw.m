function bw = hpbw(th, AdB)
% -3 dB beamwidth (deg) of the beam at the peak of a cut (AdB normalized to 0 dB)
[~, ip] = max(AdB);
i1 = ip; while i1 > 1 && AdB(i1-1) >= -3, i1 = i1 - 1; end
i2 = ip; while i2 < numel(AdB) && AdB(i2+1) >= -3, i2 = i2 + 1; end
bw = th(i2) - th(i1);
end
