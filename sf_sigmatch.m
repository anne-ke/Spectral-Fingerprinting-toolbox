function tf = sf_sigmatch(a, b)

% SF_SIGMATCH compares two signature structs (see SF_DATASIG). Numeric
% fields are compared with a small relative tolerance, NaNs count as equal,
% everything else must be identical.
%
% See also SF_DATASIG

tf = false;
if ~isstruct(a) || ~isstruct(b), return; end
if ~isequal(sort(fieldnames(a)), sort(fieldnames(b))), return; end

fn = fieldnames(a);
for i = 1:numel(fn)
    x = a.(fn{i});
    y = b.(fn{i});
    if isstruct(x)
        if ~sf_sigmatch(x, y), return; end
    elseif isnumeric(x) && isnumeric(y)
        if ~isequal(size(x), size(y)), return; end
        x = double(x(:));
        y = double(y(:));
        same = (x == y) | (isnan(x) & isnan(y)) | (abs(x - y) <= 1e-9 * abs(x));
        if ~all(same), return; end
    else
        if ~isequaln(x, y), return; end
    end
end
tf = true;

end
