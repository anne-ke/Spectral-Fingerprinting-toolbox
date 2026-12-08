function band = sf_assign_band(f, edges)

% SF_ASSIGN_BAND returns, for every frequency in f, the index of the band
% it falls in (0 = outside all bands). edges is nbands x 2 [lo hi].
% Bands are half-open [lo, hi); the band with the highest upper edge is
% closed, so the top frequency is included. There are no gaps between
% adjacent bands.

band    = zeros(size(f));
topedge = max(edges(:, 2));

for ib = 1:size(edges, 1)
    lo = edges(ib, 1);
    hi = edges(ib, 2);
    if hi == topedge
        in = f >= lo & f <= hi;
    else
        in = f >= lo & f < hi;
    end
    band(in & band == 0) = ib;
end

end
