function dofs = lt_element_dofs(nodeI, nodeJ)


dofs = [6 * (nodeI - 1) + (1:6), 6 * (nodeJ - 1) + (1:6)];

end

