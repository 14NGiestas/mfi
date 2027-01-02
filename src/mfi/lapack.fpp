#:mute
#:include "common.fpp"
#:include "src/mfi/lapack/geqp3.fypp"
#:include "src/mfi/lapack/geqr2_gerq2.fypp"
#:include "src/mfi/lapack/lartg.fypp"
#:include "src/mfi/lapack/lartgp.fypp"
#:include "src/mfi/lapack/lartv.fypp"
#:include "src/mfi/lapack/lapy2.fypp"
#:include "src/mfi/lapack/lapy3.fypp"
#:include "src/mfi/lapack/lanst.fypp"
#:include "src/mfi/lapack/langt.fypp"
#:include "src/mfi/lapack/lanhs.fypp"
#:include "src/mfi/lapack/lantp.fypp"
#:include "src/mfi/lapack/lantr.fypp"
#:include "src/mfi/lapack/lantb.fypp"
#:include "src/mfi/lapack/langb.fypp"
#:include "src/mfi/lapack/lanv2.fypp"
#:include "src/mfi/lapack/lansb.fypp"
#:include "src/mfi/lapack/lansp.fypp"
#:include "src/mfi/lapack/lansf.fypp"
#:include "src/mfi/lapack/lange.fypp"
#:include "src/mfi/lapack/lansy.fypp"
#:include "src/mfi/lapack/latrs.fypp"
#:include "src/mfi/lapack/latbs.fypp"
#:include "src/mfi/lapack/larfg.fypp"
#:include "src/mfi/lapack/larf.fypp"
#:include "src/mfi/lapack/lacpy.fypp"
#:include "src/mfi/lapack/lacgv.fypp"
#:include "src/mfi/lapack/lacrt.fypp"
#:include "src/mfi/lapack/lacrm.fypp"
#:include "src/mfi/lapack/larcm.fypp"
#:include "src/mfi/lapack/lagtm.fypp"
#:include "src/mfi/lapack/laset.fypp"
#:include "src/mfi/lapack/las2.fypp"
#:include "src/mfi/lapack/lasv2.fypp"
#:include "src/mfi/lapack/lasr.fypp"
#:include "src/mfi/lapack/lasrt.fypp"
#:include "src/mfi/lapack/lassq.fypp"
#:include "src/mfi/lapack/disna.fypp"
#:include "src/mfi/lapack/laruv.fypp"
#:include "src/mfi/lapack/larnv.fypp"
#:include "src/mfi/lapack/lauu2.fypp"
#:include "src/mfi/lapack/lauum.fypp"
#:include "src/mfi/lapack/lascl.fypp"
#:include "src/mfi/lapack/geqrf_gerqf.fypp"
#:include "src/mfi/lapack/getrf.fypp"
#:include "src/mfi/lapack/getri.fypp"
#:include "src/mfi/lapack/getrs.fypp"
#:include "src/mfi/lapack/getc2.fypp"
#:include "src/mfi/lapack/gesc2.fypp"
#:include "src/mfi/lapack/hetrf.fypp"
#:include "src/mfi/lapack/gelss.fypp"
#:include "src/mfi/lapack/ggglm.fypp"
#:include "src/mfi/lapack/gglse.fypp"
#:include "src/mfi/lapack/geev.fypp"
#:include "src/mfi/lapack/geevx.fypp"
#:include "src/mfi/lapack/gehrd.fypp"
#:include "src/mfi/lapack/hseqr.fypp"
#:include "src/mfi/lapack/hgeqz.fypp"
#:include "src/mfi/lapack/gehd2.fypp"
#:include "src/mfi/lapack/gebal.fypp"
#:include "src/mfi/lapack/gebrd.fypp"
#:include "src/mfi/lapack/gebd2.fypp"
#:include "src/mfi/lapack/orgbr_ungbr.fypp"
#:include "src/mfi/lapack/gebak.fypp"
#:include "src/mfi/lapack/ggbak.fypp"
#:include "src/mfi/lapack/ggbal.fypp"
#:include "src/mfi/lapack/gghrd.fypp"
#:include "src/mfi/lapack/orghr_unghr.fypp"
#:include "src/mfi/lapack/ormhr_unmhr.fypp"
#:include "src/mfi/lapack/ormbr_unmbr.fypp"
#:include "src/mfi/lapack/ggev.fypp"
#:include "src/mfi/lapack/ggevx.fypp"
#:include "src/mfi/lapack/ggqrf_ggrqf.fypp"
#:include "src/mfi/lapack/gesdd.fypp"
#:include "src/mfi/lapack/gesvd.fypp"
#:include "src/mfi/lapack/gejsv.fypp"
#:include "src/mfi/lapack/gesvj.fypp"
#:include "src/mfi/lapack/bdsdc.fypp"
#:include "src/mfi/lapack/gesvdx.fypp"
#:include "src/mfi/lapack/bdsqr.fypp"
#:include "src/mfi/lapack/hegv.fypp"
#:include "src/mfi/lapack/hegvx.fypp"
#:include "src/mfi/lapack/hegst.fypp"
#:include "src/mfi/lapack/hegvd.fypp"
#:include "src/mfi/lapack/pgvd.fypp"
#:include "src/mfi/lapack/bgv.fypp"
#:include "src/mfi/lapack/spgv_hpgv.fypp"
#:include "src/mfi/lapack/pgst.fypp"
#:include "src/mfi/lapack/heevd.fypp"
#:include "src/mfi/lapack/hpevd.fypp"
#:include "src/mfi/lapack/heevr.fypp"
#:include "src/mfi/lapack/heevx.fypp"
#:include "src/mfi/lapack/potrf_potri.fypp"
#:include "src/mfi/lapack/pbtf2.fypp"
#:include "src/mfi/lapack/pbtrf.fypp"
#:include "src/mfi/lapack/pbcon.fypp"
#:include "src/mfi/lapack/pbtrs.fypp"
#:include "src/mfi/lapack/pbsv.fypp"
#:include "src/mfi/lapack/pbstf.fypp"
#:include "src/mfi/lapack/bgst.fypp"
#:include "src/mfi/lapack/pbsvx.fypp"
#:include "src/mfi/lapack/gbtrf.fypp"
#:include "src/mfi/lapack/gbcon.fypp"
#:include "src/mfi/lapack/gbtrs.fypp"
#:include "src/mfi/lapack/gbbrd.fypp"
#:include "src/mfi/lapack/gbsv.fypp"
#:include "src/mfi/lapack/gbsvx.fypp"
#:include "src/mfi/lapack/gbrfs.fypp"
#:include "src/mfi/lapack/gerfs.fypp"
#:include "src/mfi/lapack/pstrf.fypp"
#:include "src/mfi/lapack/potrs.fypp"
#:include "src/mfi/lapack/porfs.fypp"
#:include "src/mfi/lapack/pocon.fypp"
#:include "src/mfi/lapack/ppcon.fypp"
#:include "src/mfi/lapack/trtrs.fypp"
#:include "src/mfi/lapack/trrfs.fypp"
#:include "src/mfi/lapack/tptrs.fypp"
#:include "src/mfi/lapack/tbtrs.fypp"
#:include "src/mfi/lapack/tprfs.fypp"
#:include "src/mfi/lapack/tbrfs.fypp"
#:include "src/mfi/lapack/tbcon.fypp"
#:include "src/mfi/lapack/tpcon.fypp"
#:include "src/mfi/lapack/gtrfs.fypp"
#:include "src/mfi/lapack/trttp_tpttr.fypp"
#:include "src/mfi/lapack/trcon.fypp"
#:include "src/mfi/lapack/trtri.fypp"
#:include "src/mfi/lapack/sytrf.fypp"
#:include "src/mfi/lapack/sytf2.fypp"
#:include "src/mfi/lapack/sytri_hetri.fypp"
#:include "src/mfi/lapack/sytrd_hetrd.fypp"
#:include "src/mfi/lapack/sycon_hecon.fypp"
#:include "src/mfi/lapack/orgqr.fypp"
#:include "src/mfi/lapack/org2l.fypp"
#:include "src/mfi/lapack/orgtr_ungtr.fypp"
#:include "src/mfi/lapack/ormtr_unmtr.fypp"
#:include "src/mfi/lapack/ormqr.fypp"
#:include "src/mfi/lapack/ormrz.fypp"
#:include "src/mfi/lapack/ormr3.fypp"
#:include "src/mfi/lapack/org2r.fypp"
#:include "src/mfi/lapack/orm2r.fypp"
#:include "src/mfi/lapack/orm2l.fypp"
#:include "src/mfi/lapack/orml2.fypp"
#:include "src/mfi/lapack/trexc.fypp"
#:include "src/mfi/lapack/tgexc.fypp"
#:include "src/mfi/lapack/pprfs.fypp"
#:include "src/mfi/lapack/hprfs.fypp"
#:include "src/mfi/lapack/pbrfs.fypp"
#:include "src/mfi/lapack/orgr2.fypp"
#:include "src/mfi/lapack/ormr2.fypp"
#:include "src/mfi/lapack/gels.fypp"
#:include "src/mfi/lapack/gelsy.fypp"
#:include "src/mfi/lapack/gecon.fypp"
#:include "src/mfi/lapack/laswp.fypp"
#:include "src/mfi/lapack/geequ.fypp"
#:include "src/mfi/lapack/laqge.fypp"
#:include "src/mfi/lapack/gbequ.fypp"
#:include "src/mfi/lapack/poequ.fypp"
#:include "src/mfi/lapack/ppequ.fypp"
#:include "src/mfi/lapack/pbequ.fypp"
#:include "src/mfi/lapack/gesv.fypp"
#:include "src/mfi/lapack/gesvx.fypp"
#:include "src/mfi/lapack/gtsv.fypp"
#:include "src/mfi/lapack/gtsvx.fypp"
#:include "src/mfi/lapack/gttrf.fypp"
#:include "src/mfi/lapack/gttrs.fypp"
#:include "src/mfi/lapack/gtts2.fypp"
#:include "src/mfi/lapack/hesv.fypp"
#:include "src/mfi/lapack/posv.fypp"
#:include "src/mfi/lapack/posvx.fypp"
#:include "src/mfi/lapack/ppsv.fypp"
#:include "src/mfi/lapack/ppsvx.fypp"
#:include "src/mfi/lapack/pptri.fypp"
#:include "src/mfi/lapack/ptri.fypp"
#:include "src/mfi/lapack/pptrf.fypp"
#:include "src/mfi/lapack/pftrf.fypp"
#:include "src/mfi/lapack/pftrs.fypp"
#:include "src/mfi/lapack/pftri.fypp"
#:include "src/mfi/lapack/tfttp_tfttr.fypp"
#:include "src/mfi/lapack/trttf.fypp"
#:include "src/mfi/lapack/sfrk.fypp"
#:include "src/mfi/lapack/tftri.fypp"
#:include "src/mfi/lapack/pptrs.fypp"
#:include "src/mfi/lapack/spsv.fypp"
#:include "src/mfi/lapack/spsvx.fypp"
#:include "src/mfi/lapack/sptrf.fypp"
#:include "src/mfi/lapack/hptrf.fypp"
#:include "src/mfi/lapack/spcon_hpcon.fypp"
#:include "src/mfi/lapack/sptrs.fypp"
#:include "src/mfi/lapack/ptsv.fypp"
#:include "src/mfi/lapack/ptsvx.fypp"
#:include "src/mfi/lapack/pttrf.fypp"
#:include "src/mfi/lapack/ptcon_gtcon.fypp"
#:include "src/mfi/lapack/pttrs.fypp"
#:include "src/mfi/lapack/ptrfs.fypp"
#:include "src/mfi/lapack/sysv.fypp"
#:include "src/mfi/lapack/sysvx.fypp"
#:include "src/mfi/lapack/sytrs_hetrs.fypp"
#:include "src/mfi/lapack/syconv.fypp"
#:include "src/mfi/lapack/heswapr.fypp"
#:include "src/mfi/lapack/herfs.fypp"
#:include "src/mfi/lapack/trsyl.fypp"
#:include "src/mfi/lapack/tgsyl.fypp"
#:include "src/mfi/lapack/trevc.fypp"
#:include "src/mfi/lapack/tgevc.fypp"
#:include "src/mfi/lapack/trsna.fypp"
#:include "src/mfi/lapack/stev.fypp"
#:include "src/mfi/lapack/stevd.fypp"
#:include "src/mfi/lapack/stevx.fypp"
#:include "src/mfi/lapack/stevr.fypp"
#:include "src/mfi/lapack/bdsvdx.fypp"
#:include "src/mfi/lapack/steqr.fypp"
#:include "src/mfi/lapack/stedc.fypp"
#:include "src/mfi/lapack/pteqr.fypp"
#:include "src/mfi/lapack/sterf.fypp"
#:include "src/mfi/lapack/syev_heev.fypp"
#:include "src/mfi/lapack/syevx.fypp"
#:include "src/mfi/lapack/sbev_hbev.fypp"
#:include "src/mfi/lapack/hbevx.fypp"
#:include "src/mfi/lapack/hbgvx.fypp"
#:include "src/mfi/lapack/hbevd.fypp"
#:include "src/mfi/lapack/hbgvd.fypp"
#:include "src/mfi/lapack/spev_hpev.fypp"
#:include "src/mfi/lapack/pevx.fypp"
#:include "src/mfi/lapack/pgvx.fypp"
#:set COLLECT = [                            &
    ('?geqp3',  DEFAULT_TYPES, geqp3),       &
    ('?geqr2',  DEFAULT_TYPES, geqr2_gerq2), &
    ('?gelq2',  DEFAULT_TYPES, geqr2_gerq2), &
    ('?geql2',  DEFAULT_TYPES, geqr2_gerq2), &
    ('?lartg',  DEFAULT_TYPES, lartg),       &
    ('?lartgp', REAL_TYPES,    lartgp),      &
    ('?lartv',  DEFAULT_TYPES, lartv),       &
    ('?lapy2',  REAL_TYPES,    lapy2),       &
    ('?lapy3',  REAL_TYPES,    lapy3),       &
    ('?lanst',  REAL_TYPES, lanst),          &
    ('?lanht',  COMPLEX_TYPES, lanst),       &
    ('?langt',  DEFAULT_TYPES, langt),       &
    ('?lanhs',  DEFAULT_TYPES, lanhs),       &
    ('?lantp',  DEFAULT_TYPES, lantp),       &
    ('?lantr',  DEFAULT_TYPES, lantr),       &
    ('?lantb',  DEFAULT_TYPES, lantb),       &
    ('?langb',  DEFAULT_TYPES, langb),       &
    ('?lanv2',  REAL_TYPES,    lanv2),       &
    ('?lansb',  DEFAULT_TYPES, lansb),       &
    ('?lansp',  DEFAULT_TYPES, lansp),       &
    ('?lansf',  REAL_TYPES,    lansf),       &
    ('?lange',  DEFAULT_TYPES, lange),       &
    ('?lanhb',  COMPLEX_TYPES, lansb),       &
    ('?lanhp',  COMPLEX_TYPES, lansp),       &
    ('?lanhf',  COMPLEX_TYPES, lansf),       &
    ('?lansy',  DEFAULT_TYPES, lansy),        &
    ('?lanhe',  COMPLEX_TYPES, lansy),        &
    ('?latrs',  DEFAULT_TYPES, latrs),       &
    ('?latbs',  DEFAULT_TYPES, latbs),       &
    ('?larfg',  DEFAULT_TYPES, larfg),       &
    ('?larf',  DEFAULT_TYPES, larf),         &
    ('?lacpy',  DEFAULT_TYPES, lacpy),       &
    ('?lacgv',  COMPLEX_TYPES, lacgv),       &
    ('?lacrt',  COMPLEX_TYPES, lacrt),       &
    ('?lacrm',  COMPLEX_TYPES, lacrm),       &
    ('?larcm',  COMPLEX_TYPES, larcm),       &
    ('?lagtm',  DEFAULT_TYPES, lagtm),       &
    ('?laset',  DEFAULT_TYPES, laset),       &
    ('?las2',   REAL_TYPES,    las2),        &
    ('?lasv2',  REAL_TYPES,    lasv2),       &
    ('?lasr',   DEFAULT_TYPES, lasr),        &
    ('?lasrt',  REAL_TYPES,    lasrt),       &
    ('?lassq',  DEFAULT_TYPES, lassq),       &
    ('?disna',  REAL_TYPES,    disna),       &
    ('?laruv',  REAL_TYPES,    laruv),       &
    ('?larnv',  DEFAULT_TYPES, larnv),       &
    ('?lauu2',  DEFAULT_TYPES, lauu2),       &
    ('?lauum',  DEFAULT_TYPES, lauum),       &
    ('?lascl',  DEFAULT_TYPES, lascl),       &
    ('?gerq2',  DEFAULT_TYPES, geqr2_gerq2), &
    ('?gelqf',  DEFAULT_TYPES, geqrf_gerqf), &
    ('?geqlf',  DEFAULT_TYPES, geqrf_gerqf), &
    ('?geqrf',  DEFAULT_TYPES, geqrf_gerqf), &
    ('?geqrfp', DEFAULT_TYPES, geqrf_gerqf), &
    ('?tzrzf',  DEFAULT_TYPES, geqrf_gerqf), &
    ('?gerqf',  DEFAULT_TYPES, geqrf_gerqf), &
    ('?getrf',  DEFAULT_TYPES, getrf),       &
    ('?getf2',  DEFAULT_TYPES, getrf),       &
    ('?getri',  DEFAULT_TYPES, getri),       &
    ('?getrs',  DEFAULT_TYPES, getrs),       &
    ('?getc2',  DEFAULT_TYPES, getc2),       &
    ('?gesc2',  DEFAULT_TYPES, gesc2),       &
    ('?hetrf',  COMPLEX_TYPES, hetrf),       &
    ('?hetri',  COMPLEX_TYPES, sytri_hetri), &
    ('?hecon',  COMPLEX_TYPES, sycon_hecon), &
    ('?hegv',   COMPLEX_TYPES, hegv),        &
    ('?sygst',  REAL_TYPES, hegst),          &
    ('?hegst',  COMPLEX_TYPES, hegst),       &
    ('?sygvd',   REAL_TYPES, hegvd),         &
    ('?hegvd',   COMPLEX_TYPES, hegvd),     &
    ('?spgvd',  REAL_TYPES, pgvd),           &
    ('?hpgvd',  COMPLEX_TYPES, pgvd),        &
    ('?sbgv',   REAL_TYPES, bgv),            &
    ('?hbgv',   COMPLEX_TYPES, bgv),         &
    ('?spgv',   REAL_TYPES, spgv_hpgv),   &
    ('?hpgv',   COMPLEX_TYPES, spgv_hpgv),   &
    ('?spgst',  REAL_TYPES, pgst),           &
    ('?hpgst',  COMPLEX_TYPES, pgst),        &
    ('?sygv',   REAL_TYPES, hegv),        &
    ('?sygvx',  REAL_TYPES, hegvx),       &
    ('?hegvx',  COMPLEX_TYPES, hegvx),    &
    ('?heevd',  COMPLEX_TYPES, heevd),       &
    ('?hpevd',  COMPLEX_TYPES, hpevd),       &
    ('?spevd',  REAL_TYPES, hpevd),          &
    ('?syevd',  REAL_TYPES, heevd),          &
    ('?heevr',  COMPLEX_TYPES, heevr),       &
    ('?syevr',  REAL_TYPES, heevr),          &
    ('?heevx',  COMPLEX_TYPES, heevx),       &
    ('?gels',   DEFAULT_TYPES, gels),        &
    ('?gelss',  DEFAULT_TYPES, gelss),       &
    ('?gelst',  DEFAULT_TYPES, gels),        &
    ('?getsls', DEFAULT_TYPES, gels),        &
    ('?gelsy',  DEFAULT_TYPES, gelsy),       &
    ('?gglse',  DEFAULT_TYPES, gglse),       &
    ('?ggglm',  DEFAULT_TYPES, ggglm),       &
    ('?geev',   DEFAULT_TYPES, geev),        &
    ('?geevx',  DEFAULT_TYPES, geevx),       &
    ('?gehrd',   DEFAULT_TYPES, gehrd),      &
    ('?hseqr',   DEFAULT_TYPES, hseqr),      &
    ('?hgeqz',   DEFAULT_TYPES, hgeqz),      &
    ('?gehd2',   DEFAULT_TYPES, gehd2),      &
    ('?gebal',   DEFAULT_TYPES, gebal),      &
    ('?gebrd',   DEFAULT_TYPES, gebrd),      &
    ('?gebd2',   DEFAULT_TYPES, gebd2),      &
    ('?orgbr',   REAL_TYPES, orgbr_ungbr),&
    ('?ungbr',   COMPLEX_TYPES, orgbr_ungbr),&
    ('?gebak',   DEFAULT_TYPES, gebak),      &
    ('?ggbak',   DEFAULT_TYPES, ggbak),      &
    ('?ggbal',   DEFAULT_TYPES, ggbal),      &
    ('?gghrd',   DEFAULT_TYPES, gghrd),      &
    ('?orghr',   REAL_TYPES, orghr_unghr),      &
    ('?ormhr',   REAL_TYPES, ormhr_unmhr),      &
    ('?ormbr',   REAL_TYPES, ormbr_unmbr),      &
    ('?unmbr',   COMPLEX_TYPES, ormbr_unmbr),   &
    ('?unghr',   COMPLEX_TYPES, orghr_unghr),      &
    ('?unmhr',   COMPLEX_TYPES, ormhr_unmhr),      &
    ('?ggev',   DEFAULT_TYPES, ggev),        &
    ('?ggevx',  DEFAULT_TYPES, ggevx),       &
    ('?ggqrf',   DEFAULT_TYPES, ggqrf_ggrqf),&
    ('?ggrqf',   DEFAULT_TYPES, ggqrf_ggrqf),&
    ('?gesdd',  DEFAULT_TYPES, gesdd),       &
    ('?gesvd',  DEFAULT_TYPES, gesvd),       &
    ('?gejsv',  REAL_TYPES,    gejsv),       &
    ('?gesvj',  REAL_TYPES,    gesvj),       &
    ('?bdsdc',  REAL_TYPES,    bdsdc),       &
    ('?bdsqr',  DEFAULT_TYPES,    bdsqr),       &
    ('?gesvdx', DEFAULT_TYPES, gesvdx),      &
    ('?orgqr',  REAL_TYPES,    orgqr),       &
    ('?orgtr',  REAL_TYPES,    orgtr_ungtr), &
    ('?ormtr',  REAL_TYPES,    ormtr_unmtr), &
    ('?orglq',  REAL_TYPES,    orgqr),       &
    ('?orgql',  REAL_TYPES,    orgqr),       &
    ('?orgrq',  REAL_TYPES,    orgqr),       &
    ('?ungqr',  COMPLEX_TYPES, orgqr),       &
    ('?ungtr',  COMPLEX_TYPES, orgtr_ungtr), &
    ('?unmtr',  COMPLEX_TYPES, ormtr_unmtr), &
    ('?unglq',  COMPLEX_TYPES, orgqr),       &
    ('?ungql',  COMPLEX_TYPES, orgqr),       &
    ('?org2l',  REAL_TYPES,    org2l),       &
    ('?ung2l',  COMPLEX_TYPES, org2l),       &
    ('?ungrq',  COMPLEX_TYPES, orgqr),       &
    ('?ormqr',  REAL_TYPES,    ormqr),       &
    ('?ormrq',  REAL_TYPES,    ormqr),       &
    ('?ormlq',  REAL_TYPES,    ormqr),       &
    ('?ormql',  REAL_TYPES,    ormqr),       &
    ('?ormrz',  REAL_TYPES,    ormrz),       &
    ('?ormr3',  REAL_TYPES,    ormr3),       &
    ('?unmqr',  COMPLEX_TYPES, ormqr),       &
    ('?unmrq',  COMPLEX_TYPES, ormqr),       &
    ('?unmlq',  COMPLEX_TYPES, ormqr),       &
    ('?unmql',  COMPLEX_TYPES, ormqr),       &
    ('?unmrz',  COMPLEX_TYPES, ormrz),       &
    ('?unmr3',  COMPLEX_TYPES, ormr3),       &
    ('?org2r',  REAL_TYPES,    org2r),       &
    ('?orgl2',  REAL_TYPES,    org2r),       &
    ('?ung2r',  COMPLEX_TYPES, org2r),       &
    ('?ungl2',  COMPLEX_TYPES, org2r),       &
    ('?orm2r',  REAL_TYPES,    orm2r),       &
    ('?unm2r',  COMPLEX_TYPES, orm2r),       &
    ('?orm2l',  REAL_TYPES,    orm2l),       &
    ('?unm2l',  COMPLEX_TYPES, orm2l),       &
    ('?orml2',  REAL_TYPES,    orml2),       &
    ('?unml2',  COMPLEX_TYPES, orml2),       &
    ('?trexc',  DEFAULT_TYPES, trexc),       &
    ('?tgexc',  DEFAULT_TYPES, tgexc),       &
    ('?pprfs',  DEFAULT_TYPES, pprfs),       &
    ('?sprfs',  REAL_TYPES,    hprfs),       &
    ('?hprfs',  COMPLEX_TYPES, hprfs),       &
    ('?pbrfs',  DEFAULT_TYPES, pbrfs),       &
    ('?orgr2',  REAL_TYPES,    orgr2),       &
    ('?ungr2',  COMPLEX_TYPES, orgr2),       &
    ('?ormr2',  REAL_TYPES,    ormr2),       &
    ('?unmr2',  COMPLEX_TYPES, ormr2),       &
    ('?potrf',  DEFAULT_TYPES, potrf_potri), &
    ('?potrf2',  DEFAULT_TYPES, potrf_potri),&
    ('?pbtf2',  DEFAULT_TYPES, pbtf2),       &
    ('?pbtrf',  DEFAULT_TYPES, pbtrf),       &
    ('?pbcon',  DEFAULT_TYPES, pbcon),       &
    ('?pbtrs',  DEFAULT_TYPES, pbtrs),       &
    ('?pbsv',  DEFAULT_TYPES, pbsv),         &
    ('?pbstf', DEFAULT_TYPES, pbstf),        &
    ('?sbgst', REAL_TYPES, bgst),            &
    ('?hbgst', COMPLEX_TYPES, bgst),         &
    ('?pbsvx', DEFAULT_TYPES, pbsvx),        &
    ('?gbtrf',  DEFAULT_TYPES, gbtrf),       &
    ('?gbtf2',  DEFAULT_TYPES, gbtrf),       &
    ('?gbcon',  DEFAULT_TYPES, gbcon),       &
    ('?gbtrs',  DEFAULT_TYPES, gbtrs),       &
    ('?gbbrd',  DEFAULT_TYPES, gbbrd),       &
    ('?gbsv',  DEFAULT_TYPES, gbsv),       &
    ('?gbsvx', DEFAULT_TYPES, gbsvx),      &
    ('?gbrfs', DEFAULT_TYPES, gbrfs),      &
    ('?gerfs', DEFAULT_TYPES, gerfs),      &
    ('?potf2',  DEFAULT_TYPES, potrf_potri), &
    ('?pstrf',  DEFAULT_TYPES, pstrf),       &
    ('?pstf2',  DEFAULT_TYPES, pstrf),       &
    ('?potri',  DEFAULT_TYPES, potrf_potri), &
    ('?potrs',  DEFAULT_TYPES, potrs),       &
    ('?porfs',  DEFAULT_TYPES, porfs),       &
    ('?pocon',  DEFAULT_TYPES, pocon),       &
    ('?ppcon',  DEFAULT_TYPES, ppcon),       &
    ('?trtrs',  DEFAULT_TYPES, trtrs),       &
    ('?trrfs',  DEFAULT_TYPES, trrfs),       &
    ('?tptrs',  DEFAULT_TYPES, tptrs),       &
    ('?tbtrs',  DEFAULT_TYPES, tbtrs),       &
    ('?tprfs',  DEFAULT_TYPES, tprfs),       &
    ('?tbrfs',  DEFAULT_TYPES, tbrfs),       &
    ('?tbcon',  DEFAULT_TYPES, tbcon),       &
    ('?tpcon',  DEFAULT_TYPES, tpcon),       &
    ('?gtrfs',  DEFAULT_TYPES, gtrfs),       &
    ('?trttp',  DEFAULT_TYPES, trttp_tpttr), &
    ('?tpttr',  DEFAULT_TYPES, trttp_tpttr), &
    ('?trcon',  DEFAULT_TYPES, trcon),       &
    ('?trtri',  DEFAULT_TYPES, trtri),       &
    ('?trti2',  DEFAULT_TYPES, trtri),       &
    ('?sytrf',  REAL_TYPES,    sytrf),       &
    ('?sytf2',  REAL_TYPES,    sytf2),       &
    ('?hetf2',  COMPLEX_TYPES, sytf2),       &
    ('?sytri',  REAL_TYPES,    sytri_hetri), &
    ('?sytrd',  REAL_TYPES,    sytrd_hetrd), &
    ('?hetrd',  COMPLEX_TYPES,    sytrd_hetrd),&
    ('?sycon',  REAL_TYPES,    sycon_hecon), &
    ('?gecon',  DEFAULT_TYPES, gecon),       &
    ('?laswp',  DEFAULT_TYPES, laswp),       &
    ('?geequ',  DEFAULT_TYPES, geequ),       &
    ('?geequb',  DEFAULT_TYPES, geequ),      &
    ('?laqge',   DEFAULT_TYPES, laqge),      &
    ('?gbequ',  DEFAULT_TYPES, gbequ),       &
    ('?gbequb',  DEFAULT_TYPES, gbequ),      &
    ('?poequ',  DEFAULT_TYPES, poequ),          &
    ('?ppequ',  DEFAULT_TYPES, ppequ),          &
    ('?pbequ',  DEFAULT_TYPES, pbequ),          &
    ('?gesv',   DEFAULT_TYPES, gesv),        &
    ('?gesvx',  DEFAULT_TYPES, gesvx),       &
    ('?gtsv',   DEFAULT_TYPES, gtsv),        &
    ('?gtsvx',  DEFAULT_TYPES, gtsvx),       &
    ('?gttrf',  DEFAULT_TYPES, gttrf),       &
    ('?gttrs',  DEFAULT_TYPES, gttrs),       &
    ('?gtts2',  DEFAULT_TYPES, gtts2),       &
    ('?hesv',   COMPLEX_TYPES, hesv),        &
    ('?posv',   DEFAULT_TYPES, posv),        &
    ('?posvx',  DEFAULT_TYPES, posvx),       &
    ('?ppsv',   DEFAULT_TYPES, ppsv),        &
    ('?ppsvx',  DEFAULT_TYPES, ppsvx),       &
    ('?pptri',   DEFAULT_TYPES, pptri),      &
    ('?sptri',   DEFAULT_TYPES, ptri),         &
    ('?hptri',   COMPLEX_TYPES, ptri),         &
    ('?pptrf',   DEFAULT_TYPES, pptrf),      &
    ('?pftrf',   DEFAULT_TYPES, pftrf),      &
    ('?pftrs',   DEFAULT_TYPES, pftrs),      &
    ('?pftri',   DEFAULT_TYPES, pftri),      &
    ('?tpttf',   DEFAULT_TYPES, tfttp_tfttr),&
    ('?tfttr',   DEFAULT_TYPES, tfttp_tfttr),&
    ('?tfttp',   DEFAULT_TYPES, tfttp_tfttr),&
    ('?trttf',   DEFAULT_TYPES, trttf),      &
    ('?sfrk',    REAL_TYPES,    sfrk),       &
    ('?hfrk',    COMPLEX_TYPES, sfrk),       &
    ('?tftri',   DEFAULT_TYPES, tftri),      &
    ('?pptrs',   DEFAULT_TYPES, pptrs),      &
    ('?spsv',   DEFAULT_TYPES, spsv),        &
    ('?spsvx',  DEFAULT_TYPES, spsvx),       &
    ('?hpsvx',  COMPLEX_TYPES, spsvx),       &
    ('?sptrf',   DEFAULT_TYPES, sptrf),        &
    ('?hptrf',   COMPLEX_TYPES, hptrf),        &
    ('?spcon',   REAL_TYPES, spcon_hpcon),  &
    ('?sptrs',   DEFAULT_TYPES, sptrs),        &
    ('?hptrs',   COMPLEX_TYPES, sptrs),        &
    ('?hpsv',   COMPLEX_TYPES, spsv),        &
    ('?ptsv',   DEFAULT_TYPES, ptsv),        &
    ('?ptsvx',  DEFAULT_TYPES, ptsvx),       &
    ('?pttrf',  DEFAULT_TYPES, pttrf),        &
    ('?ptcon',  DEFAULT_TYPES, ptcon_gtcon),  &
    ('?gtcon',  DEFAULT_TYPES, ptcon_gtcon),  &
    ('?pttrs',  DEFAULT_TYPES, pttrs),        &
    ('?ptrfs',  DEFAULT_TYPES, ptrfs),        &
    ('?sysv',   DEFAULT_TYPES, sysv),        &
    ('?sysvx',  DEFAULT_TYPES, sysvx),       &
    ('?hesvx',  COMPLEX_TYPES, sysvx),       &
    ('?sytrs',   REAL_TYPES, sytrs_hetrs),&
    ('?syconv',  DEFAULT_TYPES, syconv),     &
    ('?syswapr', REAL_TYPES,    heswapr),     &
    ('?heswapr', COMPLEX_TYPES, heswapr),     &
    ('?trsyl',   DEFAULT_TYPES, trsyl),      &
    ('?tgsyl',   DEFAULT_TYPES, tgsyl),      &
    ('?trevc',   DEFAULT_TYPES, trevc),      &
    ('?tgevc',   DEFAULT_TYPES, tgevc),      &
    ('?trsna',   DEFAULT_TYPES, trsna),      &
    ('?hetrs',   COMPLEX_TYPES, sytrs_hetrs),&
    ('?syrfs',  REAL_TYPES,    herfs),      &
    ('?herfs',  COMPLEX_TYPES, herfs),      &
    ('?stev',   REAL_TYPES,    stev),        &
    ('?stevd',   REAL_TYPES,    stevd),     &
    ('?stevx',   REAL_TYPES,    stevx),     &
    ('?stevr',   REAL_TYPES,    stevr),     &
    ('?bdsvdx',  REAL_TYPES,    bdsvdx),     &
    ('?steqr',   REAL_TYPES,    steqr),      &
    ('?stedc',   REAL_TYPES,    stedc),      &
('?pteqr',   REAL_TYPES,    pteqr),      &
    ('?sterf',   REAL_TYPES,    sterf),      &
    ('?syev',   REAL_TYPES,    syev_heev),    &
    ('?syevx',  REAL_TYPES,    syevx),        &
    ('?heev',   COMPLEX_TYPES, syev_heev),    &
    ('?sbev',   REAL_TYPES,    sbev_hbev),    &
    ('?hbev',   COMPLEX_TYPES, sbev_hbev),    &
    ('?sbevx',  REAL_TYPES,    hbevx),        &
    ('?hbevx',  COMPLEX_TYPES, hbevx),        &
    ('?sbgvx',  REAL_TYPES,    hbgvx),        &
    ('?hbgvx',  COMPLEX_TYPES, hbgvx),        &
    ('?sbevd',  REAL_TYPES,    hbevd),        &
    ('?hbevd',  COMPLEX_TYPES, hbevd),        &
    ('?sbgvd',  REAL_TYPES,    hbgvd),        &
    ('?hbgvd',  COMPLEX_TYPES, hbgvd),        &
    ('?spev',   REAL_TYPES,    spev_hpev),    &
    ('?hpev',   COMPLEX_TYPES, spev_hpev),    &
    ('?hpevx',  COMPLEX_TYPES, pevx),         &
    ('?spevx',  REAL_TYPES,    pevx),         &
    ('?spgvx',  REAL_TYPES,    pgvx),         &
    ('?hpgvx',  COMPLEX_TYPES, pgvx),         &
]
#:endmute
#:set _modname = lambda name: name.replace('?','')

#! Error helper shared by the wrappers
module mfi_lapack_util
    use f77_lapack
    implicit none
contains
    pure subroutine mfi_error(name, info)
        character(*), intent(in) :: name
        integer, intent(in) :: info
        call f77_xerbla(name, abs(info))
    end subroutine
end module

#! Per-routine modern interface modules
#:for name, supported_types, code in COLLECT
module mfi_lapack_${_modname(name)}$
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
    implicit none

$:mfi_interface(name, supported_types)

contains

$:mfi_implement(name, supported_types, code)
end module

#:endfor

!> Umbrella module - re-exports all per-routine interfaces
module mfi_lapack
    use iso_fortran_env
    use f77_lapack
    use mfi_lapack_util
#:for name, supported_types, code in COLLECT
    use mfi_lapack_${_modname(name)}$
#:endfor
    implicit none
end module
