def polynomial(ells,ms):
    result={};lineage=[];C={2:17,4:29};UH={2:F(27,28),4:F(121,28)}
    for i,j,k in [(0,1,2)]:
        angles=tuple(ells[s] for s in [i,j,k]);name=''.join(map(str,angles))
        directory=ROOT/f'data/raw/p5/D2_cross_sources/{name}/attempt1'
        cert=json.loads((directory/'certificate.json').read_text());path=directory/'complete_time_source_KS.csv'
        if cert['angles']!=list(angles) or cert['source_sha256']!=PINNED_SHA256 or not cert['same_forward_majorant_prerequisites_met']:
            raise ValueError('cross source identity/integrability not proved')
        digest=hashlib.sha256(path.read_bytes()).hexdigest()
        if digest!=cert['source_csv_sha256']:raise ValueError('exact source inventory changed')
        angular,js=angular_symbols(*angles,ms[i],ms[j])
        alpha2=sp.simplify(angular**2*js[0]**2*sp.Rational(math.prod(2*l+1 for l in angles),4))
        if not alpha2.is_Rational or not alpha2>0:raise ValueError('nonzero angular normalization required')
        angular_upper=upper_rational((arb(int(alpha2.p))/int(alpha2.q)/arb.pi()).sqrt())
        with path.open() as f:
            if not next(f).strip().endswith(PINNED_SHA256):raise ValueError('unpublished source')
            rows=list(csv.DictReader(f))
        for row in rows:
            ns=list(map(F,row['numerator'].split(';')));ds=list(map(F,row['denominator'].split(';')))
            e=len(ds)-len(ns)-2
            if e<0 or ds[0]<=0 or any(c<0 for c in ds):raise ArithmeticError('radial L1 majorant unavailable')
            radial=sum((abs(v)/(ds[0]*(e+h+1)*2**(e+h+1)) for h,v in enumerate(ns)),F(0))
            gout=12 if ells[k]==2 else 180
            base=radial*math.prod(C[l] for l in ells)*gout*angular_upper/1728
            options=[]
            for slot,key in [(i,'basis1'),(j,'basis2')]:
                ell=ells[slot]
                options.append([(0,F(1))] if int(row[key])==0 else [(0,UH[ell]*(39+9*ell*(ell+1))/4),(1,9*UH[ell])])
            for (di,ci),(dj,cj) in itertools.product(*options):
                powers=[0,0,0];powers[i]=int(row['parent1_order'])+1+di
                powers[j]=int(row['parent2_order'])+1+dj;powers[k]=2-int(row['primitive'])
                if min(powers)<0 or max(map(int,[row['horizon1'],row['horizon2'],row['primitive']]))>1:raise ArithmeticError('unsupported physical primitive/filter')
                key=tuple(powers);result[key]=result.get(key,F(0))+base*ci*cj
        lineage.append(dict(angles=angles,slots=[i,j,k],source_csv_sha256=digest,
            source_certificate_sha256=hashlib.sha256((directory/'certificate.json').read_bytes()).hexdigest(),
            angular_modulus_square_times_pi=str(alpha2),angular_modulus_rational_upper=str(angular_upper)))
    if max(map(sum,result))>11:raise ArithmeticError('more input derivative orders required')
    return result,lineage
