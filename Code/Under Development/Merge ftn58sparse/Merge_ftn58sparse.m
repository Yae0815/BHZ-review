% Merge the supercell tight-binding model with the onsite magnetic mass term.
% The geometry (abc/BR/Orbitps/dd/etc.) is kept from the supercell file.
% Hoppings/onsite terms that share the same (i,j,dx,dy,dz) key are summed.

% Load supercell TB
S1 = load('super_ftn58sparse.mat');
if isfield(S1,'SPftn58sparse'), f1 = S1.SPftn58sparse;
else, f1 = S1.ftn58sparse; end

% Load magnetic mass term (onsite, dd = 0)
S2 = load('magnetic_mass_ftn58sparse.mat'); f2 = S2.ftn58sparse;
assert(f1.norb == f2.norb, 'norb mismatch between super and mass');

% Stack all entries then sum duplicates by (i,j,dx,dy,dz)
IJ = [double(f1.ij); double(f2.ij)];
DD = [f1.dd;         f2.dd];
TT = [f1.tt;         f2.tt];

data = [IJ, DD];                              % columns: i j dx dy dz
[uniqRows, ~, ic] = unique(data, 'rows');     % unique hopping keys
TTsum = accumarray(ic, TT, [], @sum);         % sum amplitudes on duplicates
merged = [uniqRows, TTsum];

% Sort for readability
[~, ord] = sortrows(merged,[1 2]);
merged   = merged(ord,:);

f_out        = f1;   % keep geometry/info from supercell
f_out.ij     = merged(:,1:2);
f_out.dd     = merged(:,3:5);
f_out.tt     = merged(:,6);

ftn58sparse = f_out;
save('Merged_ftn58sparse.mat','ftn58sparse','-v7');
