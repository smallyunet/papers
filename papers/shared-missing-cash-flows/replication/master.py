"""Exact minimum weight hitting set on the retained conflict system."""
from collections import Counter,defaultdict
def master(w,cuts):
 assert all(isinstance(x,int) and x>0 for x in w)
 cache={}
 def solve(cs):
  if not cs:return 0,()
  if cs in cache:return cache[cs]
  assert all(cs)
  forced={next(iter(c)) for c in cs if len(c)==1}
  if forced:
   cost,sub=solve(frozenset(c for c in cs if not (c&forced)))
   return cost+sum(w[i] for i in forced),sub+tuple(sorted(forced))
  # A union-find separates independent decisions.
  parent={}
  def root(i):
   parent.setdefault(i,i)
   while i!=parent[i]:
    parent[i]=parent[parent[i]];i=parent[i]
   return i
  for c in cs:
   a=next(iter(c))
   for i in c:parent[root(i)]=root(a)
  groups=defaultdict(set)
  for c in cs:groups[root(next(iter(c)))].add(c)
  if len(groups)>1:
   ans=[solve(frozenset(v)) for v in groups.values()]
   return sum(v[0] for v in ans),sum((v[1] for v in ans),())
  d=Counter(i for c in cs for i in c)
  i=max(d,key=lambda i:(d[i]/w[i],-i))
  yes,sub=solve(frozenset(c for c in cs if i not in c))
  no=solve(frozenset(c-{i} if i in c else c for c in cs))
  ans=min((yes+w[i],(i,)+sub),no)
  cache[cs]=ans
  return ans
 cost,sub=solve(frozenset(frozenset(c) for c in cuts))
 assert cost==sum(w[i] for i in set(sub)) and all(set(sub).intersection(c) for c in cuts)
 return cost,sorted(sub)
