% function out = generate_spherical_harmonics_to_nth_order(N, XX, YY, ZZ)
%
% load spherical harmonics of orders contained in vector N for image grid specified by XX,
% YY, ZZ

function out = generate_spherical_harmonics_to_nth_order(N,XX, YY, ZZ)
nx=numel(XX(:,1,1));  ny = numel(XX(1,:,1));  nz = numel(XX(1,1,:));
XX=XX(:);
YY=YY(:);
ZZ=ZZ(:);

ind = 0;

for nn=1:numel(N)
    for mm=-N(nn):1:N(nn)
        ind=ind+1;
        temp=leg_rec_harmonic_cz(N(nn),mm,XX,YY,ZZ);
        % rescale map
        norm_ind = norm(temp);
        out(:,:,:,ind) = reshape(temp, [nx ny nz])/norm_ind;

    end
end

