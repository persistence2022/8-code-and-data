function S = lt_skew(vector)


x = vector(1);
y = vector(2);
z = vector(3);
S = [0, -z, y; z, 0, -x; -y, x, 0];

end

