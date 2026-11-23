function coil_parts = shimopt_separate_long_loops(coil_parts, min_length)
%Split loops with more than min_length points into their own groups.
%Writes coil_parts.new_loop_groups and coil_parts.new_groups.

min_group_size = 2;

new_loop_groups = {};
n = 0;

for gpi = 1:numel(coil_parts.loop_groups)
    lg = coil_parts.loop_groups{gpi}(:).';

    if numel(lg) < min_group_size
        n = n+1;  new_loop_groups{n} = lg;
        continue;
    end

    loop_size = arrayfun(@(i) size(coil_parts.contour_lines(i).uv,2), lg);
    is_big    = loop_size > min_length;

    if ~any(is_big)
        n = n+1;  new_loop_groups{n} = lg;
        continue;
    end

    for k = find(is_big)
        n = n+1;  new_loop_groups{n} = lg(k);
    end
    if any(~is_big)
        n = n+1;  new_loop_groups{n} = lg(~is_big);
    end
end

%build the group container from the contour lines
new_groups = struct('loops',{});
for gpi = 1:numel(new_loop_groups)
    lg = new_loop_groups{gpi};
    for k = 1:numel(lg)
        cl = coil_parts.contour_lines(lg(k));
        new_groups(gpi).loops(k).number_points       = size(cl.uv,2);
        new_groups(gpi).loops(k).v                   = cl.v;
        new_groups(gpi).loops(k).uv                  = cl.uv;
        new_groups(gpi).loops(k).potential           = cl.potential;
        new_groups(gpi).loops(k).current_orientation = cl.current_orientation;
    end
end

coil_parts.new_loop_groups = new_loop_groups;
coil_parts.new_groups      = new_groups;

end