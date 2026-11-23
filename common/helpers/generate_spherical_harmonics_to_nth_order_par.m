function [out, norms] = generate_spherical_harmonics_to_nth_order_par(N,XX,YY,ZZ)

nx = size(XX,1);  ny = size(XX,2);  nz = size(XX,3);

X = XX(:);  Y = YY(:);  Z = ZZ(:);

% --- build (n,m) list and linear index mapping ---
pairs = cell(numel(N),1);
for k = 1:numel(N)
    n = N(k);
    m = (-n:n).';
    pairs{k} = [repmat(n,numel(m),1), m];
end
nm = vertcat(pairs{:});   % [numTerms x 2], columns: n, m
nTerms = size(nm,1);

% --- preallocate output ---
out = zeros(nx,ny,nz,nTerms, 'like', XX);

num_cores = create_parallel_pool_new(32);

% --- parallel compute each term ---
parfor ind = 1:nTerms
    n = nm(ind,1);
    m = nm(ind,2);

    temp = leg_rec_harmonic_cz(n,m,X,Y,Z);  % !!!!!!!!!!!!! V2 DOES NOT USE RRI_NORM !!!!!!!!!!!!!!!!!
    % rescale map
    norm_ind = norm(temp);
    out(:,:,:,ind) = reshape(temp, [nx ny nz]) / norm_ind;
    norms(ind) = norm_ind;
end

end
