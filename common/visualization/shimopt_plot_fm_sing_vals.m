function shimopt_plot_fm_sing_vals(sing_vals)
    figure;

    sing_vals = sing_vals./max(sing_vals(:));
    subplot(1, 2, 1);
    plot(sing_vals, 'LineWidth', 2);
    title("Magnitudes of Singular Values - Field Map Modal Decomposition");
    xlabel("Singular Value Number");
    ylabel("Singular Value Relative Magnitude");  

    subplot(1, 2, 2)
    semilogy(sing_vals, 'LineWidth', 2);
    title("Magnitudes of Singular Values - Field Map Modal Decomposition");
    xlabel("Singular Value Number");
    ylabel("Singular Value Relative Magnitude");    
end