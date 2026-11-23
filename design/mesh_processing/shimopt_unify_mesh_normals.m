function faces = shimopt_unify_mesh_normals(faces, vertices, alignTo)
% SHIMOPT_UNIFY_MESH_NORMALS consistent triangle orientation (replacement of
% unifyMeshNormals, same result, linear time).
%
%   faces = shimopt_unify_mesh_normals(faces, vertices, 'out')
%
% Breadth-first walk over the faces (each face visited once): a neighbour
% sharing an edge in the same direction as the current face is flipped, so
% that the shared edges are always traversed in opposite directions. Then,
% as in unifyMeshNormals, all faces are flipped if the signed volume of the
% mesh (vertices centered on their mean) does not match alignTo ('out': > 0,
% 'in': < 0).
%
% unifyMeshNormals keeps duplicate faces in its front of visited faces: on
% large regular meshes (e.g. generated cylinder sectors) the front grows
% exponentially and the function never finishes.

if nargin < 3, alignTo = 'out'; end
nF = size(faces, 1);

% face adjacency through shared edges
E    = [faces(:, [1 2]); faces(:, [2 3]); faces(:, [3 1])];
fOfE = repmat((1:nF)', 3, 1);
[~, ~, g] = unique(sort(E, 2), 'rows');
[gs, order] = sort(g);
isPair = [gs(1:end-1) == gs(2:end); false];          % edge shared by exactly 2 faces
i1 = order(isPair);  i2 = order([false; isPair(1:end-1)]);
A = sparse([fOfE(i1); fOfE(i2)], [fOfE(i2); fOfE(i1)], 1, nF, nF);

% breadth-first walk, each face visited once
visited = false(nF, 1);
queue   = zeros(nF, 1);
for seed = 1:nF
    if visited(seed), continue; end
    visited(seed) = true; head = 1; tail = 1; queue(1) = seed;
    while head <= tail
        fc = queue(head); head = head + 1;
        nbs = find(A(:, fc));
        for nb = nbs(~visited(nbs))'
            shared = intersect(faces(fc, :), faces(nb, :));
            if numel(shared) == 2 && ...
                    follows(faces(fc, :), shared(1), shared(2)) == follows(faces(nb, :), shared(1), shared(2))
                faces(nb, :) = faces(nb, [2 1 3]);       % same direction -> flip the neighbour
            end
            visited(nb) = true; tail = tail + 1; queue(tail) = nb;
        end
    end
end

% global in / out alignment (same criterion as unifyMeshNormals)
if ~isempty(vertices) && any(strcmpi(alignTo, {'in', 'out'}))
    v = bsxfun(@minus, vertices, mean(vertices, 1));
    p1 = v(faces(:, 1), :); p2 = v(faces(:, 2), :); p3 = v(faces(:, 3), :);
    totalvol = sum(dot(p1, cross(p2, p3, 2), 2)) / 6;    % sum of det([p1; p2; p3]) / 6
    if (totalvol > 0 && strcmpi(alignTo, 'in')) || (totalvol < 0 && strcmpi(alignTo, 'out'))
        faces = faces(:, [2 1 3]);
    end
end
end

function tf = follows(face, a, b)
% true if vertex b comes right after vertex a in the cyclic order of face
ia = find(face == a, 1);
tf = face(mod(ia, 3) + 1) == b;
end
