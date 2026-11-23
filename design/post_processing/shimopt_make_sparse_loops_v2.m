function wire_loops_sparse = shimopt_make_sparse_loops_v2(mesh, sf_vals, wire_loops, iso_contours, potential_loops_idx)

wire_loops_sparse = {};
uv_basis = shimopt_get_uv_basis_wire_loops(mesh,wire_loops);

ncontours = numel(wire_loops);
for contouri=1:ncontours

    coil_parts.contour_lines(contouri).uv=uv_basis{contouri};
    coil_parts.contour_lines(contouri).potential=iso_contours(potential_loops_idx(contouri));
    coil_parts.contour_lines(contouri).current_orientation=sign(iso_contours(potential_loops_idx(contouri)));
    coil_parts.contour_lines(contouri).v=wire_loops{contouri}';

end

coil_parts = shimopt_topological_loop_grouping(coil_parts);

coil_parts = shimopt_separate_long_loops(coil_parts,250);

% merge groups into sprase wire loops
for gpi=1:numel(coil_parts.new_groups)

    if numel(coil_parts(1).new_groups(gpi).loops) == 1
        wire_loops_sparse{gpi} = coil_parts(1).new_groups(gpi).loops.v';
    else
        figure;
        color_map= parula(numel(coil_parts(1).new_groups));
        hold on;
        for group_ind=1:gpi%numel(coil_parts(1).new_groups)
            for loop_ind=1:numel(coil_parts(1).new_groups(group_ind).loops)
                plot3(coil_parts.new_groups(group_ind).loops(loop_ind).v(1,:),coil_parts.new_groups(group_ind).loops(loop_ind).v(2,:),coil_parts.new_groups(group_ind).loops(loop_ind).v(3,:),'color',color_map(group_ind,:),'LineWidth',2);
            end
        end
        axis equal;
        hold off;
        view(3);grid on;

        iso_contours_gpi = iso_contours(potential_loops_idx(coil_parts.new_loop_groups{gpi}));
        p = 1;  % try 0.3–0.7; lower p = more tolerant of large values
        weights = 1 ./ (abs(iso_contours_gpi).^p);
        merged_iso_contour = sum(weights .* iso_contours_gpi) / sum(weights);

        all_wire_loops_gpi = shimopt_extract_wires_ig_contour(mesh,sf_vals,merged_iso_contour);
        uv_basis_gpi       = shimopt_get_uv_basis_wire_loops(mesh,all_wire_loops_gpi);

        is_part_of_gpi=zeros(numel(all_wire_loops_gpi),1);
        for test_loop=1:numel(all_wire_loops_gpi)
            if sign(merged_iso_contour)>0
                ref_uv=coil_parts(1).contour_lines(coil_parts.new_loop_groups{gpi}(1)).uv;
            else
                ref_uv=coil_parts(1).contour_lines(coil_parts.new_loop_groups{gpi}(end)).uv;
            end
            is_part_of_gpi(test_loop) = shimopt_check_mutual_loop_inclusion(uv_basis_gpi{test_loop},ref_uv);
        end

        if isequal(is_part_of_gpi,zeros(size(is_part_of_gpi)))
            for test_loop=1:numel(all_wire_loops_gpi)
                if sign(merged_iso_contour)>0
                    ref_uv=coil_parts(1).contour_lines(coil_parts.new_loop_groups{gpi}(end)).uv;
                else
                    ref_uv=coil_parts(1).contour_lines(coil_parts.new_loop_groups{gpi}(1)).uv;
                end
                is_part_of_gpi(test_loop) = shimopt_check_mutual_loop_inclusion(uv_basis_gpi{test_loop},ref_uv);
            end
        end

        %debugging plot

        wire_loops_gpi = all_wire_loops_gpi{find(is_part_of_gpi==1,1)};

        nturns = numel(coil_parts.new_loop_groups{gpi});
        wire_loops_gpi_nturns=[];
        % ---- Duplicate loop ----
        for t = 1:nturns
            wire_loops_gpi_nturns = [wire_loops_gpi_nturns; wire_loops_gpi(1:end-1,:)];
        end

        wire_loops_sparse{gpi} = wire_loops_gpi_nturns;

    end

end

end