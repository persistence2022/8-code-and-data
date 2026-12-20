function s = lt_section_force_at(p, q, L, t)




assert(size(p,1)==12 && all(isfinite(p),'all'),'Invalid end-force input.');
assert(isscalar(L)&&isfinite(L)&&L>0,'Invalid physical member length.');
assert(isscalar(t)&&isfinite(t)&&t>=0&&t<=1,'Position must be in [0,1].');
if isempty(q),q=zeros(3,size(p,2));end
assert(size(q,1)==3 && (size(q,2)==1||size(q,2)==size(p,2)) ...
    && all(isfinite(q),'all'),'Invalid uniform load.');
x=t*L;
s=[-p(1,:)-q(1,:)*x; -p(2,:)-q(2,:)*x; -p(3,:)-q(3,:)*x; ...
    -p(4,:); -p(5,:)-p(3,:)*x-q(3,:)*x^2/2; ...
    -p(6,:)+p(2,:)*x+q(2,:)*x^2/2];
end
