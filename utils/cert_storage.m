function PJ = cert_storage(cert, J, scaled)
%CERT_STORAGE  Network storage matrix of a centralised certificate at J.
%
%   PJ = cert_storage(cert, J)          physical coordinates, P0 + sum J_i Pk{i}
%   PJ = cert_storage(cert, J, true)    scaled coordinates (Pz0, Pzk)

if nargin < 3
    scaled = false;
end
if scaled
    PJ = cert.Pz0;
    Pk = cert.Pzk;
else
    PJ = cert.P0;
    Pk = cert.Pk;
end
for i = 1:numel(Pk)
    PJ = PJ + J(i) * Pk{i};
end
end
