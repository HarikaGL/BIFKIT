function dp_panel(ax, r, model, INV, key, pair, invs, title_, cyc, logy)
%DP_PANEL  One panel of the figures of dual_phosphorylation.m: one variable of the mirror pair (its
%   partner traces the same set of curves, since the asymmetric states come in mirror-image pairs) and
%   the invariant species, each in its own colour (dp_colour: the same in all panels, so that one legend
%   below the figure serves all panels); a thin dotted horizontal line marks the closed form of
%   Appendix 1 where there is one.
%   r: result of bk_bifurcation; model: its model; INV: struct of the closed-form values; key: the case;
%   pair, invs: names of the variables; title_: the figure of the article that the panel reproduces (printed in the log);
%   cyc: saved cycles or []; logy: logarithmic concentration axis.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
shown = [pair(1), invs];
hold(ax, 'on');
ys = [];
for i = 1:numel(shown)
    v = shown{i}; col = dp_colour(v);
    % plot the diagram of one variable: stable solid, unstable dashed, markers at LP, HB and BP; [BIFKIT]
    % 'label' names the variable in the legend of the figure
    bk_plot(r, v, 'ax', ax, 'color', col, 'show_nonphysical', false, 'label', v);
    k = find(strcmp(model.var_names, v), 1);
    if ~isempty(cyc) && ~isempty(k)
        dp_cyc_plot(ax, cyc, model, v, col);
        ys = [ys; cyc.xmax(:, k); cyc.xmin(:, k)]; %#ok<AGROW>
    end
    if isfield(INV, key) && isfield(INV.(key), v)
        yline(ax, INV.(key).(v), ':', 'Color', col, 'LineWidth', 1.5, 'HandleVisibility', 'off');
    end
    for b = r.branches
        sel = b.physical(:) & b.lam(:) <= r.lam_range(2);
        % values of a variable or aux output along the branch
        if any(sel), ys = [ys; bk_output(r.num, v, b.x(sel, :), b.lam(sel))]; end %#ok<AGROW>   [BIFKIT]
    end
end
ylabel(ax, 'concentration');
if logy
    set(ax, 'YScale', 'log');
    pos = ys(ys > 0);
    ylim(ax, [0.5 * min(pos), 2 * max(pos)]);
else
    ylim(ax, [0, 1.08 * max(ys)]);
end
title(ax, title_, 'Interpreter', 'none');      % not drawn: bk_savefig prints it in the log next to the panel letter
end
