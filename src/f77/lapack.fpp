#:mute
#:include "common.fpp"
#:include "src/f77/lapack/lartg.fypp"
#:include "src/f77/lapack/lartgp.fypp"
#:include "src/f77/lapack/lartv.fypp"
#:include "src/f77/lapack/lapy2.fypp"
#:include "src/f77/lapack/lapy3.fypp"
#:include "src/f77/lapack/lanst.fypp"
#:include "src/f77/lapack/langt.fypp"
#:include "src/f77/lapack/lanhs.fypp"
#:include "src/f77/lapack/lantp.fypp"
#:include "src/f77/lapack/lantr.fypp"
#:include "src/f77/lapack/lantb.fypp"
#:include "src/f77/lapack/langb.fypp"
#:include "src/f77/lapack/lanv2.fypp"
#:include "src/f77/lapack/lansb.fypp"
#:include "src/f77/lapack/lansp.fypp"
#:include "src/f77/lapack/lansf.fypp"
#:include "src/f77/lapack/lange.fypp"
#:include "src/f77/lapack/lansy.fypp"
#:include "src/f77/lapack/latrs.fypp"
#:include "src/f77/lapack/latbs.fypp"
#:include "src/f77/lapack/larfg.fypp"
#:include "src/f77/lapack/larf.fypp"
#:include "src/f77/lapack/lacpy.fypp"
#:include "src/f77/lapack/lacgv.fypp"
#:include "src/f77/lapack/lacrt.fypp"
#:include "src/f77/lapack/lacrm.fypp"
#:include "src/f77/lapack/larcm.fypp"
#:include "src/f77/lapack/lagtm.fypp"
#:include "src/f77/lapack/laset.fypp"
#:include "src/f77/lapack/las2.fypp"
#:include "src/f77/lapack/lasv2.fypp"
#:include "src/f77/lapack/lasr.fypp"
#:include "src/f77/lapack/lasrt.fypp"
#:include "src/f77/lapack/lassq.fypp"
#:include "src/f77/lapack/disna.fypp"
#:include "src/f77/lapack/laruv.fypp"
#:include "src/f77/lapack/larnv.fypp"
#:include "src/f77/lapack/lauu2.fypp"
#:include "src/f77/lapack/lauum.fypp"
#:include "src/f77/lapack/lascl.fypp"
#:include "src/f77/lapack/geqp3.fypp"
#:include "src/f77/lapack/geqr2_gerq2.fypp"
#:include "src/f77/lapack/geqrf_gerqf.fypp"
#:include "src/f77/lapack/geev.fypp"
#:include "src/f77/lapack/geevx.fypp"
#:include "src/f77/lapack/gehrd.fypp"
#:include "src/f77/lapack/hseqr.fypp"
#:include "src/f77/lapack/hgeqz.fypp"
#:include "src/f77/lapack/gehd2.fypp"
#:include "src/f77/lapack/gebal.fypp"
#:include "src/f77/lapack/gebrd.fypp"
#:include "src/f77/lapack/gebd2.fypp"
#:include "src/f77/lapack/orgbr_ungbr.fypp"
#:include "src/f77/lapack/gebak.fypp"
#:include "src/f77/lapack/ggbak.fypp"
#:include "src/f77/lapack/ggbal.fypp"
#:include "src/f77/lapack/gghrd.fypp"
#:include "src/f77/lapack/orghr_unghr.fypp"
#:include "src/f77/lapack/ormhr_unmhr.fypp"
#:include "src/f77/lapack/ormbr_unmbr.fypp"
#:include "src/f77/lapack/ggev.fypp"
#:include "src/f77/lapack/ggevx.fypp"
#:include "src/f77/lapack/ggqrf_ggrqf.fypp"
#:include "src/f77/lapack/gesdd.fypp"
#:include "src/f77/lapack/getrf.fypp"
#:include "src/f77/lapack/getri.fypp"
#:include "src/f77/lapack/getrs.fypp"
#:include "src/f77/lapack/getc2.fypp"
#:include "src/f77/lapack/gesc2.fypp"
#:include "src/f77/lapack/hetrf.fypp"
#:include "src/f77/lapack/gesvd.fypp"
#:include "src/f77/lapack/gejsv.fypp"
#:include "src/f77/lapack/gesvj.fypp"
#:include "src/f77/lapack/bdsdc.fypp"
#:include "src/f77/lapack/gesvdx.fypp"
#:include "src/f77/lapack/bdsqr.fypp"
#:include "src/f77/lapack/hegv.fypp"
#:include "src/f77/lapack/hegvx.fypp"
#:include "src/f77/lapack/hegst.fypp"
#:include "src/f77/lapack/hegvd.fypp"
#:include "src/f77/lapack/pgvd.fypp"
#:include "src/f77/lapack/bgv.fypp"
#:include "src/f77/lapack/spgv_hpgv.fypp"
#:include "src/f77/lapack/pgst.fypp"
#:include "src/f77/lapack/heevx.fypp"
#:include "src/f77/lapack/heevr.fypp"
#:include "src/f77/lapack/heevd.fypp"
#:include "src/f77/lapack/hpevd.fypp"
#:include "src/f77/lapack/potrf_potri.fypp"
#:include "src/f77/lapack/pbtf2.fypp"
#:include "src/f77/lapack/pbtrf.fypp"
#:include "src/f77/lapack/pbcon.fypp"
#:include "src/f77/lapack/pbtrs.fypp"
#:include "src/f77/lapack/pbsv.fypp"
#:include "src/f77/lapack/pbstf.fypp"
#:include "src/f77/lapack/bgst.fypp"
#:include "src/f77/lapack/pbsvx.fypp"
#:include "src/f77/lapack/gbtrf.fypp"
#:include "src/f77/lapack/gbcon.fypp"
#:include "src/f77/lapack/gbtrs.fypp"
#:include "src/f77/lapack/gbbrd.fypp"
#:include "src/f77/lapack/gbsv.fypp"
#:include "src/f77/lapack/gbsvx.fypp"
#:include "src/f77/lapack/gbrfs.fypp"
#:include "src/f77/lapack/gerfs.fypp"
#:include "src/f77/lapack/pstrf.fypp"
#:include "src/f77/lapack/potrs.fypp"
#:include "src/f77/lapack/porfs.fypp"
#:include "src/f77/lapack/pocon.fypp"
#:include "src/f77/lapack/gels_gelst_getsls.fypp"
#:include "src/f77/lapack/gelsd.fypp"
#:include "src/f77/lapack/gelss.fypp"
#:include "src/f77/lapack/gelsy.fypp"
#:include "src/f77/lapack/gglse.fypp"
#:include "src/f77/lapack/gglsm.fypp"
#:include "src/f77/lapack/org2r_orgr2_ung2r_ungr2.fypp"
#:include "src/f77/lapack/orgqr_orgrq_ungqr_ungrq.fypp"
#:include "src/f77/lapack/org2l.fypp"
#:include "src/f77/lapack/orgtr_ungtr.fypp"
#:include "src/f77/lapack/ormtr_unmtr.fypp"
#:include "src/f77/lapack/orm2r_ormr2_unm2r_unmr2.fypp"
#:include "src/f77/lapack/orm2l.fypp"
#:include "src/f77/lapack/orml2.fypp"
#:include "src/f77/lapack/trexc.fypp"
#:include "src/f77/lapack/tgexc.fypp"
#:include "src/f77/lapack/pprfs.fypp"
#:include "src/f77/lapack/ppcon.fypp"
#:include "src/f77/lapack/hprfs.fypp"
#:include "src/f77/lapack/pbrfs.fypp"
#:include "src/f77/lapack/ormqr_ormrq_unmqr_unmrq.fypp"
#:include "src/f77/lapack/ormrz.fypp"
#:include "src/f77/lapack/ormr3.fypp"
#:include "src/f77/lapack/trtrs.fypp"
#:include "src/f77/lapack/trrfs.fypp"
#:include "src/f77/lapack/tptrs.fypp"
#:include "src/f77/lapack/tbtrs.fypp"
#:include "src/f77/lapack/tprfs.fypp"
#:include "src/f77/lapack/tbrfs.fypp"
#:include "src/f77/lapack/tbcon.fypp"
#:include "src/f77/lapack/tpcon.fypp"
#:include "src/f77/lapack/gtrfs.fypp"
#:include "src/f77/lapack/trttp_tpttr.fypp"
#:include "src/f77/lapack/trcon.fypp"
#:include "src/f77/lapack/trtri.fypp"
#:include "src/f77/lapack/sytrf.fypp"
#:include "src/f77/lapack/sytf2.fypp"
#:include "src/f77/lapack/sytri_hetri.fypp"
#:include "src/f77/lapack/sytrd_hetrd.fypp"
#:include "src/f77/lapack/sycon_hecon.fypp"
#:include "src/f77/lapack/gecon.fypp"
#:include "src/f77/lapack/laswp.fypp"
#:include "src/f77/lapack/geequ.fypp"
#:include "src/f77/lapack/laqge.fypp"
#:include "src/f77/lapack/gbequ.fypp"
#:include "src/f77/lapack/poequ.fypp"
#:include "src/f77/lapack/ppequ.fypp"
#:include "src/f77/lapack/pbequ.fypp"
#:include "src/f77/lapack/gesv.fypp"
#:include "src/f77/lapack/gesvx.fypp"
#:include "src/f77/lapack/gtsv.fypp"
#:include "src/f77/lapack/gtsvx.fypp"
#:include "src/f77/lapack/gttrf.fypp"
#:include "src/f77/lapack/gttrs.fypp"
#:include "src/f77/lapack/gtts2.fypp"
#:include "src/f77/lapack/hesv.fypp"
#:include "src/f77/lapack/posv.fypp"
#:include "src/f77/lapack/posvx.fypp"
#:include "src/f77/lapack/ppsv.fypp"
#:include "src/f77/lapack/ppsvx.fypp"
#:include "src/f77/lapack/pptri.fypp"
#:include "src/f77/lapack/ptri.fypp"
#:include "src/f77/lapack/pptrf.fypp"
#:include "src/f77/lapack/pftrf.fypp"
#:include "src/f77/lapack/pftrs.fypp"
#:include "src/f77/lapack/pftri.fypp"
#:include "src/f77/lapack/tfttp_tfttr.fypp"
#:include "src/f77/lapack/trttf.fypp"
#:include "src/f77/lapack/sfrk.fypp"
#:include "src/f77/lapack/tftri.fypp"
#:include "src/f77/lapack/pptrs.fypp"
#:include "src/f77/lapack/spsv.fypp"
#:include "src/f77/lapack/spsvx.fypp"
#:include "src/f77/lapack/sptrf.fypp"
#:include "src/f77/lapack/hptrf.fypp"
#:include "src/f77/lapack/spcon_hpcon.fypp"
#:include "src/f77/lapack/sptrs.fypp"
#:include "src/f77/lapack/ptsv.fypp"
#:include "src/f77/lapack/ptsvx.fypp"
#:include "src/f77/lapack/pttrf.fypp"
#:include "src/f77/lapack/ptcon_gtcon.fypp"
#:include "src/f77/lapack/pttrs.fypp"
#:include "src/f77/lapack/ptrfs.fypp"
#:include "src/f77/lapack/sysv.fypp"
#:include "src/f77/lapack/sysvx.fypp"
#:include "src/f77/lapack/sytrs_hetrs.fypp"
#:include "src/f77/lapack/syconv.fypp"
#:include "src/f77/lapack/heswapr.fypp"
#:include "src/f77/lapack/herfs.fypp"
#:include "src/f77/lapack/trsyl.fypp"
#:include "src/f77/lapack/tgsyl.fypp"
#:include "src/f77/lapack/trevc.fypp"
#:include "src/f77/lapack/tgevc.fypp"
#:include "src/f77/lapack/trsna.fypp"
#:include "src/f77/lapack/stev.fypp"
#:include "src/f77/lapack/stevd.fypp"
#:include "src/f77/lapack/stevx.fypp"
#:include "src/f77/lapack/stevr.fypp"
#:include "src/f77/lapack/bdsvdx.fypp"
#:include "src/f77/lapack/steqr.fypp"
#:include "src/f77/lapack/stedc.fypp"
#:include "src/f77/lapack/pteqr.fypp"
#:include "src/f77/lapack/sterf.fypp"
#:include "src/f77/lapack/syev_heev.fypp"
#:include "src/f77/lapack/syevx.fypp"
#:include "src/f77/lapack/sbev_hbev.fypp"
#:include "src/f77/lapack/hbevx.fypp"
#:include "src/f77/lapack/hbgvx.fypp"
#:include "src/f77/lapack/hbevd.fypp"
#:include "src/f77/lapack/hbgvd.fypp"
#:include "src/f77/lapack/spev_hpev.fypp"
#:include "src/f77/lapack/pevx.fypp"
#:include "src/f77/lapack/pgvx.fypp"
#:set COLLECT = [                                  &
    ('?geqp3',  DEFAULT_TYPES, geqp3),             &
    ('?geqr2',  DEFAULT_TYPES, geqr2_gerq2),       &
    ('?gelq2',  DEFAULT_TYPES, geqr2_gerq2),       &
    ('?geql2',  DEFAULT_TYPES, geqr2_gerq2),       &
    ('?gerq2',  DEFAULT_TYPES, geqr2_gerq2),       &
    ('?gelqf',  DEFAULT_TYPES, geqrf_gerqf),       &
    ('?geqlf',  DEFAULT_TYPES, geqrf_gerqf),       &
    ('?geqrf',  DEFAULT_TYPES, geqrf_gerqf),       &
    ('?geqrfp', DEFAULT_TYPES, geqrf_gerqf),       &
    ('?tzrzf',  DEFAULT_TYPES, geqrf_gerqf),       &
    ('?gerqf',  DEFAULT_TYPES, geqrf_gerqf),       &
    ('?getrf',  DEFAULT_TYPES, getrf),             &
    ('?getf2',  DEFAULT_TYPES, getrf),             &
    ('?getri',  DEFAULT_TYPES, getri),             &
    ('?getrs',  DEFAULT_TYPES, getrs),             &
    ('?getc2',  DEFAULT_TYPES, getc2),             &
    ('?gesc2',  DEFAULT_TYPES, gesc2),             &
    ('?hetrf',  COMPLEX_TYPES, hetrf),             &
    ('?hetri',  COMPLEX_TYPES, sytri_hetri),       &
    ('?hecon',  COMPLEX_TYPES, sycon_hecon),       &
    ('?hegv',   COMPLEX_TYPES, hegv),              &
    ('?sygst',  REAL_TYPES, hegst),                &
    ('?hegst',  COMPLEX_TYPES, hegst),             &
    ('?sygvd',   REAL_TYPES, hegvd),               &
    ('?hegvd',   COMPLEX_TYPES, hegvd),           &
    ('?spgvd',  REAL_TYPES, pgvd),                 &
    ('?hpgvd',  COMPLEX_TYPES, pgvd),              &
    ('?sbgv',   REAL_TYPES, bgv),                  &
    ('?hbgv',   COMPLEX_TYPES, bgv),               &
    ('?spgv',   REAL_TYPES, spgv_hpgv),         &
    ('?hpgv',   COMPLEX_TYPES, spgv_hpgv),         &
    ('?spgst',  REAL_TYPES, pgst),                 &
    ('?hpgst',  COMPLEX_TYPES, pgst),              &
    ('?sygv',   REAL_TYPES, hegv),              &
    ('?sygvx',  REAL_TYPES, hegvx),             &
    ('?hegvx',  COMPLEX_TYPES, hegvx),          &
    ('?heevd',  COMPLEX_TYPES, heevd),             &
    ('?hpevd',  COMPLEX_TYPES, hpevd),             &
    ('?spevd',  REAL_TYPES, hpevd),                &
    ('?syevd',  REAL_TYPES, heevd),                &
    ('?geev',   DEFAULT_TYPES, geev),              &
    ('?geevx',  DEFAULT_TYPES, geevx),             &
    ('?gehrd',   DEFAULT_TYPES, gehrd),            &
    ('?hseqr',   DEFAULT_TYPES, hseqr),            &
    ('?hgeqz',   DEFAULT_TYPES, hgeqz),            &
    ('?gehd2',   DEFAULT_TYPES, gehd2),            &
    ('?gebal',   DEFAULT_TYPES, gebal),            &
    ('?gebrd',   DEFAULT_TYPES, gebrd),            &
    ('?gebd2',   DEFAULT_TYPES, gebd2),            &
    ('?orgbr',   REAL_TYPES, orgbr_ungbr),      &
    ('?ungbr',   COMPLEX_TYPES, orgbr_ungbr),      &
    ('?gebak',   DEFAULT_TYPES, gebak),            &
    ('?ggbak',   DEFAULT_TYPES, ggbak),            &
    ('?ggbal',   DEFAULT_TYPES, ggbal),            &
    ('?gghrd',   DEFAULT_TYPES, gghrd),            &
    ('?orghr',   REAL_TYPES, orghr_unghr),            &
    ('?ormhr',   REAL_TYPES, ormhr_unmhr),            &
    ('?ormbr',   REAL_TYPES, ormbr_unmbr),            &
    ('?unmbr',   COMPLEX_TYPES, ormbr_unmbr),         &
    ('?unghr',   COMPLEX_TYPES, orghr_unghr),            &
    ('?unmhr',   COMPLEX_TYPES, ormhr_unmhr),            &
    ('?ggev',   DEFAULT_TYPES, ggev),              &
    ('?ggevx',  DEFAULT_TYPES, ggevx),             &
    ('?ggqrf',   DEFAULT_TYPES, ggqrf_ggrqf),      &
    ('?ggrqf',   DEFAULT_TYPES, ggqrf_ggrqf),      &
    ('?gesdd',  DEFAULT_TYPES, gesdd),             &
    ('?gesvd',  DEFAULT_TYPES, gesvd),             &
    ('?gejsv',  REAL_TYPES,    gejsv),             &
    ('?gesvj',  REAL_TYPES,    gesvj),             &
    ('?bdsdc',  REAL_TYPES,    bdsdc),             &
    ('?bdsqr',  DEFAULT_TYPES,    bdsqr),             &
    ('?gesvdx', DEFAULT_TYPES, gesvdx),            &
    ('?potrf',  DEFAULT_TYPES, potrf_potri),       &
    ('?potrf2',  DEFAULT_TYPES, potrf_potri),      &
    ('?pbtf2',  DEFAULT_TYPES, pbtf2),             &
    ('?pbtrf',  DEFAULT_TYPES, pbtrf),             &
    ('?pbcon',  DEFAULT_TYPES, pbcon),             &
    ('?pbtrs',  DEFAULT_TYPES, pbtrs),             &
    ('?pbsv',  DEFAULT_TYPES, pbsv),               &
    ('?pbstf', DEFAULT_TYPES, pbstf),              &
    ('?sbgst', REAL_TYPES, bgst),                  &
    ('?hbgst', COMPLEX_TYPES, bgst),               &
    ('?pbsvx', DEFAULT_TYPES, pbsvx),              &
    ('?gbtrf',  DEFAULT_TYPES, gbtrf),             &
    ('?gbtf2',  DEFAULT_TYPES, gbtrf),             &
    ('?gbcon',  DEFAULT_TYPES, gbcon),             &
    ('?gbtrs',  DEFAULT_TYPES, gbtrs),             &
    ('?gbbrd',  DEFAULT_TYPES, gbbrd),             &
    ('?gbsv',  DEFAULT_TYPES, gbsv),             &
    ('?gbsvx', DEFAULT_TYPES, gbsvx),            &
    ('?gbrfs', DEFAULT_TYPES, gbrfs),            &
    ('?gerfs', DEFAULT_TYPES, gerfs),            &
    ('?potf2',  DEFAULT_TYPES, potrf_potri),       &
    ('?pstrf',  DEFAULT_TYPES, pstrf),             &
    ('?pstf2',  DEFAULT_TYPES, pstrf),             &
    ('?potri',  DEFAULT_TYPES, potrf_potri),       &
    ('?potrs',  DEFAULT_TYPES, potrs),             &
    ('?porfs',  DEFAULT_TYPES, porfs),             &
    ('?pocon',  DEFAULT_TYPES, pocon),             &
    ('?ppcon',  DEFAULT_TYPES, ppcon),             &
    ('?heevx',  COMPLEX_TYPES, heevx),             &
    ('?heevr',  COMPLEX_TYPES, heevr),             &
    ('?syevr',  REAL_TYPES, heevr),                &
    ('?gels',   DEFAULT_TYPES, gels_gelst_getsls), &
    ('?gelst',  DEFAULT_TYPES, gels_gelst_getsls), &
    ('?getsls', DEFAULT_TYPES, gels_gelst_getsls), &
    ('?gelsd',  DEFAULT_TYPES, gelsd),             &
    ('?gelss',  DEFAULT_TYPES, gelss),             &
    ('?gelsy',  DEFAULT_TYPES, gelsy),             &
    ('?gglse',  DEFAULT_TYPES, gglse),             &
    ('?ggglm',  DEFAULT_TYPES, gglsm),             &
    ('?org2r',  REAL_TYPES,    org2r_orgr2_ung2r_ungr2), &
    ('?orgl2',  REAL_TYPES,    org2r_orgr2_ung2r_ungr2), &
    ('?orgr2',  REAL_TYPES,    org2r_orgr2_ung2r_ungr2), &
    ('?orm2r',  REAL_TYPES,    orm2r_ormr2_unm2r_unmr2), &
    ('?ormr2',  REAL_TYPES,    orm2r_ormr2_unm2r_unmr2), &
    ('?ormqr',  REAL_TYPES,    ormqr_ormrq_unmqr_unmrq), &
    ('?ormrq',  REAL_TYPES,    ormqr_ormrq_unmqr_unmrq), &
    ('?ormlq',  REAL_TYPES,    ormqr_ormrq_unmqr_unmrq), &
    ('?ormql',  REAL_TYPES,    ormqr_ormrq_unmqr_unmrq), &
    ('?ormrz',  REAL_TYPES,    ormrz),             &
    ('?ormr3',  REAL_TYPES,    ormr3),             &
    ('?orgqr',  REAL_TYPES,    orgqr_orgrq_ungqr_ungrq), &
    ('?orgtr',  REAL_TYPES,    orgtr_ungtr), &
    ('?ormtr',  REAL_TYPES,    ormtr_unmtr), &
    ('?orglq',  REAL_TYPES,    orgqr_orgrq_ungqr_ungrq), &
    ('?orgql',  REAL_TYPES,    orgqr_orgrq_ungqr_ungrq), &
    ('?orgrq',  REAL_TYPES,    orgqr_orgrq_ungqr_ungrq), &
    ('?ung2r',  COMPLEX_TYPES, org2r_orgr2_ung2r_ungr2), &
    ('?ungl2',  COMPLEX_TYPES, org2r_orgr2_ung2r_ungr2), &
    ('?ungr2',  COMPLEX_TYPES, org2r_orgr2_ung2r_ungr2), &
    ('?unm2r',  COMPLEX_TYPES, orm2r_ormr2_unm2r_unmr2), &
    ('?orm2l',  REAL_TYPES,    orm2l),             &
    ('?unm2l',  COMPLEX_TYPES, orm2l),             &
    ('?orml2',  REAL_TYPES,    orml2),             &
    ('?unml2',  COMPLEX_TYPES, orml2),             &
    ('?trexc',  DEFAULT_TYPES, trexc),             &
    ('?tgexc',  DEFAULT_TYPES, tgexc),             &
    ('?pprfs',  DEFAULT_TYPES, pprfs),             &
    ('?sprfs',  REAL_TYPES,    hprfs),             &
    ('?hprfs',  COMPLEX_TYPES, hprfs),             &
    ('?pbrfs',  DEFAULT_TYPES, pbrfs),             &
    ('?unmr2',  COMPLEX_TYPES, orm2r_ormr2_unm2r_unmr2), &
    ('?unmqr',  COMPLEX_TYPES, ormqr_ormrq_unmqr_unmrq), &
    ('?unmrq',  COMPLEX_TYPES, ormqr_ormrq_unmqr_unmrq), &
    ('?unmlq',  COMPLEX_TYPES, ormqr_ormrq_unmqr_unmrq), &
    ('?unmql',  COMPLEX_TYPES, ormqr_ormrq_unmqr_unmrq), &
    ('?unmrz',  COMPLEX_TYPES, ormrz),             &
    ('?unmr3',  COMPLEX_TYPES, ormr3),             &
    ('?ungqr',  COMPLEX_TYPES, orgqr_orgrq_ungqr_ungrq), &
    ('?ungtr',  COMPLEX_TYPES, orgtr_ungtr), &
    ('?unmtr',  COMPLEX_TYPES, ormtr_unmtr), &
    ('?unglq',  COMPLEX_TYPES, orgqr_orgrq_ungqr_ungrq), &
    ('?ungql',  COMPLEX_TYPES, orgqr_orgrq_ungqr_ungrq), &
    ('?org2l',  REAL_TYPES,    org2l),             &
    ('?ung2l',  COMPLEX_TYPES, org2l),             &
    ('?ungrq',  COMPLEX_TYPES, orgqr_orgrq_ungqr_ungrq), &
    ('?lartg',  DEFAULT_TYPES, lartg),             &
    ('?lartgp', REAL_TYPES,    lartgp),            &
    ('?lartv',  DEFAULT_TYPES, lartv),             &
    ('?lapy2',  REAL_TYPES,    lapy2),             &
    ('?lapy3',  REAL_TYPES,    lapy3),             &
    ('?lanst',  REAL_TYPES, lanst),                &
    ('?lanht',  COMPLEX_TYPES, lanst),             &
    ('?langt',  DEFAULT_TYPES, langt),             &
    ('?lanhs',  DEFAULT_TYPES, lanhs),             &
    ('?lantp',  DEFAULT_TYPES, lantp),             &
    ('?lantr',  DEFAULT_TYPES, lantr),             &
    ('?lantb',  DEFAULT_TYPES, lantb),             &
    ('?langb',  DEFAULT_TYPES, langb),             &
    ('?lanv2',  REAL_TYPES,    lanv2),             &
    ('?lansb',  DEFAULT_TYPES, lansb),             &
    ('?lansp',  DEFAULT_TYPES, lansp),             &
    ('?lansf',  REAL_TYPES,    lansf),             &
    ('?lange',  DEFAULT_TYPES, lange),             &
    ('?lanhb',  COMPLEX_TYPES, lansb),             &
    ('?lanhp',  COMPLEX_TYPES, lansp),             &
    ('?lanhf',  COMPLEX_TYPES, lansf),             &
    ('?lansy',  DEFAULT_TYPES, lansy),             &
    ('?lanhe',  COMPLEX_TYPES, lansy),             &
    ('?latrs',  DEFAULT_TYPES, latrs),             &
    ('?latbs',  DEFAULT_TYPES, latbs),             &
    ('?larfg',  DEFAULT_TYPES, larfg),             &
    ('?larf',  DEFAULT_TYPES, larf),               &
    ('?lacpy',  DEFAULT_TYPES, lacpy),             &
    ('?lacgv',  COMPLEX_TYPES, lacgv),             &
    ('?lacrt',  COMPLEX_TYPES, lacrt),             &
    ('?lacrm',  COMPLEX_TYPES, lacrm),             &
    ('?larcm',  COMPLEX_TYPES, larcm),             &
    ('?lagtm',  DEFAULT_TYPES, lagtm),             &
    ('?laset',  DEFAULT_TYPES, laset),             &
    ('?las2',   REAL_TYPES,    las2),              &
    ('?lasv2',  REAL_TYPES,    lasv2),             &
    ('?lasr',   DEFAULT_TYPES, lasr),              &
    ('?lasrt',  REAL_TYPES,    lasrt),             &
    ('?lassq',  DEFAULT_TYPES, lassq),             &
    ('?disna',  REAL_TYPES,    disna),             &
    ('?laruv',  REAL_TYPES,    laruv),             &
    ('?larnv',  DEFAULT_TYPES, larnv),             &
    ('?lauu2',  DEFAULT_TYPES, lauu2),             &
    ('?lauum',  DEFAULT_TYPES, lauum),             &
    ('?lascl',  DEFAULT_TYPES, lascl),             &
    ('?trtrs',  DEFAULT_TYPES, trtrs),             &
    ('?trrfs',  DEFAULT_TYPES, trrfs),             &
    ('?tptrs',  DEFAULT_TYPES, tptrs),             &
    ('?tbtrs',  DEFAULT_TYPES, tbtrs),             &
    ('?tprfs',  DEFAULT_TYPES, tprfs),             &
    ('?tbrfs',  DEFAULT_TYPES, tbrfs),             &
    ('?tbcon',  DEFAULT_TYPES, tbcon),             &
    ('?tpcon',  DEFAULT_TYPES, tpcon),             &
    ('?gtrfs',  DEFAULT_TYPES, gtrfs),             &
    ('?trttp',  DEFAULT_TYPES, trttp_tpttr),       &
    ('?tpttr',  DEFAULT_TYPES, trttp_tpttr),       &
    ('?trcon',  DEFAULT_TYPES, trcon),             &
    ('?trtri',  DEFAULT_TYPES, trtri),             &
    ('?trti2',  DEFAULT_TYPES, trtri),             &
    ('?sytrf',  REAL_TYPES,    sytrf),             &
    ('?sytf2',  REAL_TYPES,    sytf2),             &
    ('?hetf2',  COMPLEX_TYPES, sytf2),             &
    ('?sytri',  REAL_TYPES,    sytri_hetri),       &
    ('?sytrd',  REAL_TYPES,    sytrd_hetrd),       &
    ('?hetrd',  COMPLEX_TYPES,    sytrd_hetrd),    &
    ('?sycon',  REAL_TYPES,    sycon_hecon),       &
    ('?gecon',  DEFAULT_TYPES, gecon),             &
    ('?laswp',  DEFAULT_TYPES, laswp),             &
    ('?geequ',  DEFAULT_TYPES, geequ),             &
    ('?geequb',  DEFAULT_TYPES, geequ),            &
    ('?laqge',   DEFAULT_TYPES, laqge),            &
    ('?gbequ',  DEFAULT_TYPES, gbequ),             &
    ('?gbequb',  DEFAULT_TYPES, gbequ),            &
    ('?poequ',  DEFAULT_TYPES, poequ),          &
    ('?ppequ',  DEFAULT_TYPES, ppequ),          &
    ('?pbequ',  DEFAULT_TYPES, pbequ),          &
    ('?gesv',   DEFAULT_TYPES, gesv),              &
    ('?gesvx',  DEFAULT_TYPES, gesvx),             &
    ('?gtsv',   DEFAULT_TYPES, gtsv),              &
    ('?gtsvx',  DEFAULT_TYPES, gtsvx),             &
    ('?gttrf',  DEFAULT_TYPES, gttrf),             &
    ('?gttrs',  DEFAULT_TYPES, gttrs),             &
    ('?gtts2',  DEFAULT_TYPES, gtts2),             &
    ('?hesv',   COMPLEX_TYPES, hesv),              &
    ('?posv',   DEFAULT_TYPES, posv),              &
    ('?posvx',  DEFAULT_TYPES, posvx),             &
    ('?ppsv',   DEFAULT_TYPES, ppsv),              &
    ('?ppsvx',  DEFAULT_TYPES, ppsvx),             &
    ('?pptri',   DEFAULT_TYPES, pptri),            &
    ('?sptri',   DEFAULT_TYPES, ptri),             &
    ('?hptri',   COMPLEX_TYPES, ptri),             &
    ('?pptrf',   DEFAULT_TYPES, pptrf),            &
    ('?pftrf',   DEFAULT_TYPES, pftrf),            &
    ('?pftrs',   DEFAULT_TYPES, pftrs),            &
    ('?pftri',   DEFAULT_TYPES, pftri),            &
    ('?tpttf',   DEFAULT_TYPES, tfttp_tfttr),      &
    ('?tfttr',   DEFAULT_TYPES, tfttp_tfttr),      &
    ('?tfttp',   DEFAULT_TYPES, tfttp_tfttr),      &
    ('?trttf',   DEFAULT_TYPES, trttf),            &
    ('?sfrk',    REAL_TYPES,    sfrk),             &
    ('?hfrk',    COMPLEX_TYPES, sfrk),             &
    ('?tftri',   DEFAULT_TYPES, tftri),            &
    ('?pptrs',   DEFAULT_TYPES, pptrs),            &
    ('?spsv',   DEFAULT_TYPES, spsv),              &
    ('?spsvx',  DEFAULT_TYPES, spsvx),             &
    ('?hpsvx',  COMPLEX_TYPES, spsvx),             &
    ('?sptrf',   DEFAULT_TYPES, sptrf),              &
    ('?hptrf',   COMPLEX_TYPES, hptrf),              &
    ('?spcon',   REAL_TYPES, spcon_hpcon),        &
    ('?sptrs',   DEFAULT_TYPES, sptrs),              &
    ('?hptrs',   COMPLEX_TYPES, sptrs),              &
    ('?hpsv',   COMPLEX_TYPES, spsv),              &
    ('?ptsv',   DEFAULT_TYPES, ptsv),              &
    ('?ptsvx',  DEFAULT_TYPES, ptsvx),             &
    ('?pttrf',  DEFAULT_TYPES, pttrf),              &
    ('?ptcon',  DEFAULT_TYPES, ptcon_gtcon),        &
    ('?gtcon',  DEFAULT_TYPES, ptcon_gtcon),        &
    ('?pttrs',  DEFAULT_TYPES, pttrs),              &
    ('?ptrfs',  DEFAULT_TYPES, ptrfs),              &
    ('?sysv',   DEFAULT_TYPES, sysv),              &
    ('?sysvx',  DEFAULT_TYPES, sysvx),             &
    ('?hesvx',  COMPLEX_TYPES, sysvx),             &
    ('?sytrs',   REAL_TYPES, sytrs_hetrs),      &
    ('?syconv',  DEFAULT_TYPES, syconv),           &
    ('?syswapr', REAL_TYPES,    heswapr),           &
    ('?heswapr', COMPLEX_TYPES, heswapr),           &
    ('?trsyl',   DEFAULT_TYPES, trsyl),            &
    ('?tgsyl',   DEFAULT_TYPES, tgsyl),            &
    ('?trevc',   DEFAULT_TYPES, trevc),            &
    ('?tgevc',   DEFAULT_TYPES, tgevc),            &
    ('?trsna',   DEFAULT_TYPES, trsna),            &
    ('?hetrs',   COMPLEX_TYPES, sytrs_hetrs),      &
    ('?syrfs',  REAL_TYPES,    herfs),             &
    ('?herfs',  COMPLEX_TYPES, herfs),             &
    ('?stev',   REAL_TYPES,    stev),               &
    ('?stevd',   REAL_TYPES,    stevd),            &
    ('?stevx',   REAL_TYPES,    stevx),            &
    ('?stevr',   REAL_TYPES,    stevr),            &
    ('?bdsvdx',  REAL_TYPES,    bdsvdx),            &
    ('?steqr',   DEFAULT_TYPES,    steqr),             &
    ('?stedc',   DEFAULT_TYPES,    stedc),             &
('?pteqr',   DEFAULT_TYPES,    pteqr),             &
    ('?sterf',   REAL_TYPES,    sterf),             &
    ('?syev',   REAL_TYPES,    syev_heev),          &
    ('?syevx',  REAL_TYPES,    syevx),              &
    ('?heev',   COMPLEX_TYPES, syev_heev),          &
    ('?sbev',   REAL_TYPES,    sbev_hbev),          &
    ('?hbev',   COMPLEX_TYPES, sbev_hbev),          &
    ('?sbevx',  REAL_TYPES,    hbevx),               &
    ('?hbevx',  COMPLEX_TYPES, hbevx),               &
    ('?sbgvx',  REAL_TYPES,    hbgvx),                &
    ('?hbgvx',  COMPLEX_TYPES, hbgvx),                &
    ('?sbevd',  REAL_TYPES,    hbevd),               &
    ('?hbevd',  COMPLEX_TYPES, hbevd),               &
    ('?sbgvd',  REAL_TYPES,    hbgvd),                &
    ('?hbgvd',  COMPLEX_TYPES, hbgvd),                &
    ('?spev',   REAL_TYPES,    spev_hpev),          &
    ('?hpev',   COMPLEX_TYPES, spev_hpev),          &
    ('?hpevx',  COMPLEX_TYPES, pevx),               &
    ('?spevx',  REAL_TYPES,    pevx),               &
    ('?spgvx',  REAL_TYPES,    pgvx),                &
    ('?hpgvx',  COMPLEX_TYPES, pgvx),               &
]
#:endmute
#:set _modname = lambda name: name.replace('?','')

#! Per-routine F77 interface modules
#:for name, supported_types, code in COLLECT
module f77_lapack_${_modname(name)}$
    use iso_fortran_env
    implicit none

$:f77_original(name, supported_types, code)
end module

#:endfor

!> Umbrella module - re-exports all per-routine interfaces
module f77_lapack
    use iso_fortran_env
#:for name, supported_types, code in COLLECT
    use f77_lapack_${_modname(name)}$
#:endfor
    implicit none

    interface f77_xerbla
        pure subroutine xerbla(name,info)
            character(*), intent(in) :: name
            integer, intent(in) :: info
        end subroutine
    end interface f77_xerbla

end module

