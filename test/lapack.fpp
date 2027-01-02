#:include "common.fpp"
#:include "test/lapack/macros/geqp3.fypp"
#:include "test/lapack/macros/geqr2_gerq2.fypp"
#:include "test/lapack/macros/lartg.fypp"
#:include "test/lapack/macros/lartgp.fypp"
#:include "test/lapack/macros/lartv.fypp"
#:include "test/lapack/macros/lapy2.fypp"
#:include "test/lapack/macros/lapy3.fypp"
#:include "test/lapack/macros/lanst.fypp"
#:include "test/lapack/macros/langt.fypp"
#:include "test/lapack/macros/lanhs.fypp"
#:include "test/lapack/macros/lantp.fypp"
#:include "test/lapack/macros/lantr.fypp"
#:include "test/lapack/macros/lantb.fypp"
#:include "test/lapack/macros/langb.fypp"
#:include "test/lapack/macros/lanv2.fypp"
#:include "test/lapack/macros/lansb.fypp"
#:include "test/lapack/macros/lansp.fypp"
#:include "test/lapack/macros/lansf.fypp"
#:include "test/lapack/macros/lange.fypp"
#:include "test/lapack/macros/lansy.fypp"
#:include "test/lapack/macros/latrs.fypp"
#:include "test/lapack/macros/latbs.fypp"
#:include "test/lapack/macros/larfg.fypp"
#:include "test/lapack/macros/larf.fypp"
#:include "test/lapack/macros/lacpy.fypp"
#:include "test/lapack/macros/lacgv.fypp"
#:include "test/lapack/macros/lacrt.fypp"
#:include "test/lapack/macros/lacrm.fypp"
#:include "test/lapack/macros/larcm.fypp"
#:include "test/lapack/macros/lagtm.fypp"
#:include "test/lapack/macros/laset.fypp"
#:include "test/lapack/macros/las2.fypp"
#:include "test/lapack/macros/lasv2.fypp"
#:include "test/lapack/macros/lasr.fypp"
#:include "test/lapack/macros/lasrt.fypp"
#:include "test/lapack/macros/lassq.fypp"
#:include "test/lapack/macros/disna.fypp"
#:include "test/lapack/macros/laruv.fypp"
#:include "test/lapack/macros/larnv.fypp"
#:include "test/lapack/macros/lauu2.fypp"
#:include "test/lapack/macros/lauum.fypp"
#:include "test/lapack/macros/lascl.fypp"
#:include "test/lapack/macros/geqrf_gerqf.fypp"
#:include "test/lapack/macros/tzrzf.fypp"
#:include "test/lapack/macros/gels.fypp"
#:include "test/lapack/macros/gelss.fypp"
#:include "test/lapack/macros/gelsy.fypp"
#:include "test/lapack/macros/gecon.fypp"
#:include "test/lapack/macros/laswp.fypp"
#:include "test/lapack/macros/geequ.fypp"
#:include "test/lapack/macros/laqge.fypp"
#:include "test/lapack/macros/gbequ.fypp"
#:include "test/lapack/macros/poequ.fypp"
#:include "test/lapack/macros/ppequ.fypp"
#:include "test/lapack/macros/pbequ.fypp"
#:include "test/lapack/macros/gesv.fypp"
#:include "test/lapack/macros/gesvx.fypp"
#:include "test/lapack/macros/ggglm.fypp"
#:include "test/lapack/macros/gglse.fypp"
#:include "test/lapack/macros/gtsv.fypp"
#:include "test/lapack/macros/gtsvx.fypp"
#:include "test/lapack/macros/gttrf.fypp"
#:include "test/lapack/macros/gttrs.fypp"
#:include "test/lapack/macros/gtts2.fypp"
#:include "test/lapack/macros/hesv.fypp"
#:include "test/lapack/macros/posv.fypp"
#:include "test/lapack/macros/posvx.fypp"
#:include "test/lapack/macros/ppsv.fypp"
#:include "test/lapack/macros/ppsvx.fypp"
#:include "test/lapack/macros/pptri.fypp"
#:include "test/lapack/macros/ptri.fypp"
#:include "test/lapack/macros/pptrf.fypp"
#:include "test/lapack/macros/pftrf.fypp"
#:include "test/lapack/macros/pftrs.fypp"
#:include "test/lapack/macros/pftri.fypp"
#:include "test/lapack/macros/tfttp_tfttr.fypp"
#:include "test/lapack/macros/trttf.fypp"
#:include "test/lapack/macros/sfrk.fypp"
#:include "test/lapack/macros/tftri.fypp"
#:include "test/lapack/macros/pptrs.fypp"
#:include "test/lapack/macros/spsv.fypp"
#:include "test/lapack/macros/spsvx.fypp"
#:include "test/lapack/macros/sptrf.fypp"
#:include "test/lapack/macros/hptrf.fypp"
#:include "test/lapack/macros/spcon_hpcon.fypp"
#:include "test/lapack/macros/sptrs.fypp"
#:include "test/lapack/macros/ptsv.fypp"
#:include "test/lapack/macros/ptsvx.fypp"
#:include "test/lapack/macros/pttrf.fypp"
#:include "test/lapack/macros/ptcon_gtcon.fypp"
#:include "test/lapack/macros/pttrs.fypp"
#:include "test/lapack/macros/ptrfs.fypp"
#:include "test/lapack/macros/sysv.fypp"
#:include "test/lapack/macros/sysvx.fypp"
#:include "test/lapack/macros/sytrs_hetrs.fypp"
#:include "test/lapack/macros/syconv.fypp"
#:include "test/lapack/macros/heswapr.fypp"
#:include "test/lapack/macros/herfs.fypp"
#:include "test/lapack/macros/trsyl.fypp"
#:include "test/lapack/macros/tgsyl.fypp"
#:include "test/lapack/macros/trevc.fypp"
#:include "test/lapack/macros/tgevc.fypp"
#:include "test/lapack/macros/trsna.fypp"
#:include "test/lapack/macros/stev.fypp"
#:include "test/lapack/macros/stevd.fypp"
#:include "test/lapack/macros/stevx.fypp"
#:include "test/lapack/macros/stevr.fypp"
#:include "test/lapack/macros/bdsvdx.fypp"
#:include "test/lapack/macros/steqr.fypp"
#:include "test/lapack/macros/stedc.fypp"
#:include "test/lapack/macros/pteqr.fypp"
#:include "test/lapack/macros/sterf.fypp"
#:include "test/lapack/macros/syev_heev.fypp"
#:include "test/lapack/macros/syevx.fypp"
#:include "test/lapack/macros/sbev_hbev.fypp"
#:include "test/lapack/macros/hbevx.fypp"
#:include "test/lapack/macros/hbgvx.fypp"
#:include "test/lapack/macros/hbevd.fypp"
#:include "test/lapack/macros/hbgvd.fypp"
#:include "test/lapack/macros/spev_hpev.fypp"
#:include "test/lapack/macros/pevx.fypp"
#:include "test/lapack/macros/pgvx.fypp"
#:include "test/lapack/macros/geev.fypp"
#:include "test/lapack/macros/geevx.fypp"
#:include "test/lapack/macros/gehrd.fypp"
#:include "test/lapack/macros/hseqr.fypp"
#:include "test/lapack/macros/hgeqz.fypp"
#:include "test/lapack/macros/gehd2.fypp"
#:include "test/lapack/macros/gebal.fypp"
#:include "test/lapack/macros/gebrd.fypp"
#:include "test/lapack/macros/gebd2.fypp"
#:include "test/lapack/macros/orgbr_ungbr.fypp"
#:include "test/lapack/macros/gebak.fypp"
#:include "test/lapack/macros/ggbak.fypp"
#:include "test/lapack/macros/ggbal.fypp"
#:include "test/lapack/macros/gghrd.fypp"
#:include "test/lapack/macros/orghr_unghr.fypp"
#:include "test/lapack/macros/ormhr_unmhr.fypp"
#:include "test/lapack/macros/ormbr_unmbr.fypp"
#:include "test/lapack/macros/ggev.fypp"
#:include "test/lapack/macros/ggevx.fypp"
#:include "test/lapack/macros/ggqrf_ggrqf.fypp"
#:include "test/lapack/macros/gesdd.fypp"
#:include "test/lapack/macros/gesvd.fypp"
#:include "test/lapack/macros/gejsv.fypp"
#:include "test/lapack/macros/gesvj.fypp"
#:include "test/lapack/macros/bdsdc.fypp"
#:include "test/lapack/macros/gesvdx.fypp"
#:include "test/lapack/macros/bdsqr.fypp"
#:include "test/lapack/macros/getrf.fypp"
#:include "test/lapack/macros/getri.fypp"
#:include "test/lapack/macros/getrs.fypp"
#:include "test/lapack/macros/getc2.fypp"
#:include "test/lapack/macros/heevd.fypp"
#:include "test/lapack/macros/hpevd.fypp"
#:include "test/lapack/macros/heevr.fypp"
#:include "test/lapack/macros/heevx.fypp"
#:include "test/lapack/macros/hegv.fypp"
#:include "test/lapack/macros/hegvx.fypp"
#:include "test/lapack/macros/hegst.fypp"
#:include "test/lapack/macros/hegvd.fypp"
#:include "test/lapack/macros/pgvd.fypp"
#:include "test/lapack/macros/bgv.fypp"
#:include "test/lapack/macros/spgv_hpgv.fypp"
#:include "test/lapack/macros/pgst.fypp"
#:include "test/lapack/macros/hetrf.fypp"
#:include "test/lapack/macros/org2r.fypp"
#:include "test/lapack/macros/orgqr.fypp"
#:include "test/lapack/macros/org2l.fypp"
#:include "test/lapack/macros/orgtr_ungtr.fypp"
#:include "test/lapack/macros/ormtr_unmtr.fypp"
#:include "test/lapack/macros/orgr2.fypp"
#:include "test/lapack/macros/ung2r.fypp"
#:include "test/lapack/macros/ungr2.fypp"
#:include "test/lapack/macros/orm2r.fypp"
#:include "test/lapack/macros/orm2l.fypp"
#:include "test/lapack/macros/orml2.fypp"
#:include "test/lapack/macros/trexc.fypp"
#:include "test/lapack/macros/tgexc.fypp"
#:include "test/lapack/macros/pprfs.fypp"
#:include "test/lapack/macros/hprfs.fypp"
#:include "test/lapack/macros/pbrfs.fypp"
#:include "test/lapack/macros/ormqr.fypp"
#:include "test/lapack/macros/ormrz.fypp"
#:include "test/lapack/macros/ormr3.fypp"
#:include "test/lapack/macros/unmrq.fypp"
#:include "test/lapack/macros/unmlq.fypp"
#:include "test/lapack/macros/unmql.fypp"
#:include "test/lapack/macros/ormrq.fypp"
#:include "test/lapack/macros/ormlq.fypp"
#:include "test/lapack/macros/ormql.fypp"
#:include "test/lapack/macros/ormr2.fypp"
#:include "test/lapack/macros/unm2r.fypp"
#:include "test/lapack/macros/unmr2.fypp"
#:include "test/lapack/macros/pocon.fypp"
#:include "test/lapack/macros/ppcon.fypp"
#:include "test/lapack/macros/potrf_potri.fypp"
#:include "test/lapack/macros/pbtf2.fypp"
#:include "test/lapack/macros/pbtrf.fypp"
#:include "test/lapack/macros/pbcon.fypp"
#:include "test/lapack/macros/pbtrs.fypp"
#:include "test/lapack/macros/pbsv.fypp"
#:include "test/lapack/macros/pbstf.fypp"
#:include "test/lapack/macros/bgst.fypp"
#:include "test/lapack/macros/pbsvx.fypp"
#:include "test/lapack/macros/gbtrf.fypp"
#:include "test/lapack/macros/gbcon.fypp"
#:include "test/lapack/macros/gbtrs.fypp"
#:include "test/lapack/macros/gbbrd.fypp"
#:include "test/lapack/macros/gbsv.fypp"
#:include "test/lapack/macros/gbsvx.fypp"
#:include "test/lapack/macros/gbrfs.fypp"
#:include "test/lapack/macros/gerfs.fypp"
#:include "test/lapack/macros/pstrf.fypp"
#:include "test/lapack/macros/potrs.fypp"
#:include "test/lapack/macros/porfs.fypp"
#:include "test/lapack/macros/sytrf.fypp"
#:include "test/lapack/macros/sytf2.fypp"
#:include "test/lapack/macros/sytri_hetri.fypp"
#:include "test/lapack/macros/sytrd_hetrd.fypp"
#:include "test/lapack/macros/sycon_hecon.fypp"
#:include "test/lapack/macros/trtrs.fypp"
#:include "test/lapack/macros/trrfs.fypp"
#:include "test/lapack/macros/tptrs.fypp"
#:include "test/lapack/macros/tbtrs.fypp"
#:include "test/lapack/macros/tprfs.fypp"
#:include "test/lapack/macros/tbrfs.fypp"
#:include "test/lapack/macros/tbcon.fypp"
#:include "test/lapack/macros/tpcon.fypp"
#:include "test/lapack/macros/gtrfs.fypp"
#:include "test/lapack/macros/trttp_tpttr.fypp"
#:include "test/lapack/macros/trcon.fypp"
#:include "test/lapack/macros/trtri.fypp"

#:set _COLLECT = [                                                          &
     ('?geqp3', DEFAULT_TYPES,    geqp3),                                   &
     ('?geqr2', DEFAULT_TYPES,    geqr2_gerq2),                             &
     ('?gelq2', DEFAULT_TYPES,    geqr2_gerq2),                             &
     ('?geql2', DEFAULT_TYPES,    geqr2_gerq2),                             &
     ('?lartg', DEFAULT_TYPES,    lartg),                                    &
     ('?lartgp', REAL_TYPES,      lartgp),                                  &
     ('?lartv', DEFAULT_TYPES,    lartv),                                    &
     ('?lapy2', REAL_TYPES,       lapy2),                                    &
     ('?lapy3', REAL_TYPES,       lapy3),                                    &
     ('?lanst', REAL_TYPES,      lanst),                                   &
     ('?lanht', COMPLEX_TYPES,   lanst),                                   &
     ('?langt', DEFAULT_TYPES,    langt),                                   &
     ('?lanhs', DEFAULT_TYPES,    lanhs),                                   &
     ('?lantp', DEFAULT_TYPES,    lantp),                                   &
     ('?lantr', DEFAULT_TYPES,    lantr),                                   &
     ('?lantb', DEFAULT_TYPES,    lantb),                                   &
     ('?langb', DEFAULT_TYPES,    langb),                                   &
     ('?lanv2', REAL_TYPES,       lanv2),                                   &
     ('?lansb', DEFAULT_TYPES,    lansb),                                   &
     ('?lansp', DEFAULT_TYPES,    lansp),                                   &
     ('?lansf', REAL_TYPES,       lansf),                                   &
     ('?lange', DEFAULT_TYPES,    lange),                                   &
     ('?lanhb', COMPLEX_TYPES,   lansb),                                   &
     ('?lanhp', COMPLEX_TYPES,   lansp),                                   &
     ('?lanhf', COMPLEX_TYPES,   lansf),                                   &
     ('?lansy', DEFAULT_TYPES,    lansy),                                   &
     ('?lanhe', COMPLEX_TYPES,   lansy),                                   &
     ('?latrs', DEFAULT_TYPES,    latrs),                                    &
     ('?latbs', DEFAULT_TYPES,    latbs),                                    &
     ('?larfg', DEFAULT_TYPES,    larfg),                                    &
     ('?larf', DEFAULT_TYPES,    larf),                                      &
     ('?lacpy', DEFAULT_TYPES,    lacpy),                                    &
     ('?lacgv', COMPLEX_TYPES,    lacgv),                                    &
     ('?lacrt', COMPLEX_TYPES,    lacrt),                                    &
     ('?lacrm', COMPLEX_TYPES,    lacrm),                                    &
     ('?larcm', COMPLEX_TYPES,    larcm),                                    &
     ('?lagtm', DEFAULT_TYPES,    lagtm),                                    &
     ('?laset', DEFAULT_TYPES,    laset),                                    &
     ('?las2',  REAL_TYPES,       las2),                                     &
     ('?lasv2', REAL_TYPES,       lasv2),                                    &
     ('?lasr',  DEFAULT_TYPES,    lasr),                                     &
     ('?lasrt', REAL_TYPES,       lasrt),                                    &
     ('?lassq', DEFAULT_TYPES,    lassq),                                    &
     ('?disna', REAL_TYPES,       disna),                                   &
     ('?laruv', REAL_TYPES,       laruv),                                   &
     ('?larnv', DEFAULT_TYPES,    larnv),                                   &
     ('?lauu2', DEFAULT_TYPES,    lauu2),                                    &
     ('?lauum', DEFAULT_TYPES,    lauum),                                    &
     ('?lascl', DEFAULT_TYPES,    lascl),                                    &
     ('?gerq2', DEFAULT_TYPES,    geqr2_gerq2),                             &
     ('?gelqf', DEFAULT_TYPES,    geqrf_gerqf),                             &
     ('?geqlf', DEFAULT_TYPES,    geqrf_gerqf),                             &
     ('?geqrf', DEFAULT_TYPES,    geqrf_gerqf),                             &
     ('?geqrfp', DEFAULT_TYPES,    geqrf_gerqf),                            &
     ('?tzrzf', DEFAULT_TYPES,    tzrzf),                             &
     ('?gerqf', DEFAULT_TYPES,    geqrf_gerqf),                             &
     ('?gels',  DEFAULT_TYPES,    gels),                                    &
     ('?gelss', DEFAULT_TYPES,    gelss),                                   &
     ('?gelst', DEFAULT_TYPES,    gels),                                    &
     ('?getsls', DEFAULT_TYPES,   gels),                                    &
     ('?gelsy', DEFAULT_TYPES,    gelsy),                                   &
     ('?gglse', DEFAULT_TYPES,    gglse),                                   &
     ('?ggglm', DEFAULT_TYPES,    ggglm),                                   &
     ('?geev',  DEFAULT_TYPES,    geev),                                    &
     ('?geevx', DEFAULT_TYPES,    geevx),                                   &
     ('?gehrd',  DEFAULT_TYPES,    gehrd),                                  &
     ('?hseqr',  DEFAULT_TYPES,    hseqr),                                  &
     ('?hgeqz',  DEFAULT_TYPES,    hgeqz),                                  &
     ('?gehd2',  DEFAULT_TYPES,    gehd2),                                  &
     ('?gebal',  DEFAULT_TYPES,    gebal),                                  &
     ('?gebrd',  DEFAULT_TYPES,    gebrd),                                  &
     ('?gebd2',  DEFAULT_TYPES,    gebd2),                                  &
     ('?orgbr',  REAL_TYPES,    orgbr_ungbr),                            &
     ('?ungbr',  COMPLEX_TYPES,    orgbr_ungbr),                            &
     ('?gebak',  DEFAULT_TYPES,    gebak),                                  &
     ('?ggbak',  DEFAULT_TYPES,    ggbak),                                  &
     ('?ggbal',  DEFAULT_TYPES,    ggbal),                                  &
     ('?gghrd',  DEFAULT_TYPES,    gghrd),                                  &
     ('?orghr',  REAL_TYPES,    orghr_unghr),                                  &
     ('?ormhr',  REAL_TYPES,    ormhr_unmhr),                                  &
     ('?ormbr',  REAL_TYPES,    ormbr_unmbr),                                  &
     ('?unmbr',  COMPLEX_TYPES,    ormbr_unmbr),                               &
     ('?unghr',  COMPLEX_TYPES,    orghr_unghr),                                  &
     ('?unmhr',  COMPLEX_TYPES,    ormhr_unmhr),                                  &
     ('?ggev',  DEFAULT_TYPES,    ggev),                                    &
     ('?ggevx', DEFAULT_TYPES,    ggevx),                                   &
     ('?ggqrf',  DEFAULT_TYPES,    ggqrf_ggrqf),                            &
     ('?ggrqf',  DEFAULT_TYPES,    ggqrf_ggrqf),                            &
     ('?gesdd', DEFAULT_TYPES,    gesdd),                                   &
     ('?gesvd', DEFAULT_TYPES,    gesvd),                                   &
     ('?gejsv', REAL_TYPES,       gejsv),                                   &
     ('?gesvj', REAL_TYPES,       gesvj),                                   &
     ('?bdsdc', REAL_TYPES,      bdsdc),                                   &
     ('?bdsqr', DEFAULT_TYPES,      bdsqr),                                   &
     ('?gesvdx', DEFAULT_TYPES,    gesvdx),                                  &
     ('?gecon', DEFAULT_TYPES,    gecon),                                   &
     ('?laswp', DEFAULT_TYPES,    laswp),                                   &
     ('?geequ', DEFAULT_TYPES,    geequ),                                   &
     ('?geequb', DEFAULT_TYPES,    geequ),                                  &
     ('?laqge',  DEFAULT_TYPES,    laqge),                                  &
     ('?gbequ', DEFAULT_TYPES,    gbequ),                                   &
     ('?gbequb', DEFAULT_TYPES,    gbequ),                                  &
     ('?poequ', DEFAULT_TYPES,    poequ),           &
     ('?ppequ', DEFAULT_TYPES,    ppequ),           &
     ('?pbequ', DEFAULT_TYPES,    pbequ),           &
     ('?gesv',  DEFAULT_TYPES,    gesv),                                    &
     ('?gesvx', DEFAULT_TYPES,    gesvx),                                   &
     ('?gtsv',  DEFAULT_TYPES,    gtsv),                                    &
     ('?gtsvx', DEFAULT_TYPES,    gtsvx),                                   &
     ('?gttrf',  DEFAULT_TYPES,    gttrf),                                  &
     ('?gttrs',  DEFAULT_TYPES,    gttrs),                                  &
     ('?gtts2',  DEFAULT_TYPES,    gtts2),                                  &
     ('?hesv',  COMPLEX_TYPES,    hesv),                                    &
     ('?posv',  DEFAULT_TYPES,    posv),                                    &
     ('?posvx', DEFAULT_TYPES,    posvx),                                   &
     ('?ppsv',  DEFAULT_TYPES,    ppsv),                                    &
     ('?ppsvx', DEFAULT_TYPES,    ppsvx),                                   &
     ('?pptri',  DEFAULT_TYPES,    pptri),                                  &
     ('?sptri',  DEFAULT_TYPES,    ptri),                                    &
     ('?hptri',  COMPLEX_TYPES,    ptri),                                    &
     ('?pptrf',  DEFAULT_TYPES,    pptrf),                                  &
     ('?pftrf',  DEFAULT_TYPES,    pftrf),                                  &
     ('?pftrs',  DEFAULT_TYPES,    pftrs),                                  &
     ('?pftri',  DEFAULT_TYPES,    pftri),                                  &
     ('?tpttf',  DEFAULT_TYPES,    tfttp_tfttr),                            &
     ('?tfttr',  DEFAULT_TYPES,    tfttp_tfttr),                            &
     ('?tfttp',  DEFAULT_TYPES,    tfttp_tfttr),                            &
     ('?trttf',  DEFAULT_TYPES,    trttf),                                  &
     ('?sfrk',   REAL_TYPES,       sfrk),                                   &
     ('?hfrk',   COMPLEX_TYPES,    sfrk),                                   &
     ('?tftri',  DEFAULT_TYPES,    tftri),                                  &
     ('?pptrs',  DEFAULT_TYPES,    pptrs),                                  &
     ('?spsv',  DEFAULT_TYPES,    spsv),                                    &
     ('?spsvx', DEFAULT_TYPES,    spsvx),                                   &
     ('?hpsvx', COMPLEX_TYPES,   spsvx),                                   &
     ('?sptrf',  DEFAULT_TYPES,    sptrf),                                    &
     ('?hptrf',  COMPLEX_TYPES,    hptrf),                                    &
     ('?spcon',  REAL_TYPES,    spcon_hpcon),                              &
     ('?sptrs',  DEFAULT_TYPES,    sptrs),                                    &
     ('?hptrs',  COMPLEX_TYPES,    sptrs),                                    &
     ('?hpsv',  COMPLEX_TYPES,    spsv),                                    &
     ('?ptsv',  DEFAULT_TYPES,    ptsv),                                    &
     ('?ptsvx', DEFAULT_TYPES,    ptsvx),                                   &
     ('?pttrf', DEFAULT_TYPES,    pttrf),                                    &
     ('?ptcon', DEFAULT_TYPES,    ptcon_gtcon),                              &
     ('?gtcon', DEFAULT_TYPES,    ptcon_gtcon),                              &
     ('?pttrs', DEFAULT_TYPES,    pttrs),                                    &
     ('?ptrfs', DEFAULT_TYPES,    ptrfs),                                    &
     ('?sysv',  DEFAULT_TYPES,    sysv),                                    &
     ('?sysvx', DEFAULT_TYPES,    sysvx),                                   &
     ('?hesvx', COMPLEX_TYPES,   sysvx),                                   &
     ('?sytrs',  REAL_TYPES,    sytrs_hetrs),                            &
     ('?syconv', DEFAULT_TYPES,    syconv),                                 &
     ('?syswapr', REAL_TYPES,      heswapr),                                &
     ('?heswapr', COMPLEX_TYPES,   heswapr),                                &
     ('?syrfs',  REAL_TYPES,    herfs),                                  &
     ('?herfs',  COMPLEX_TYPES, herfs),                                  &
     ('?trsyl',  DEFAULT_TYPES,    trsyl),                                  &
     ('?tgsyl',  DEFAULT_TYPES,    tgsyl),                                  &
     ('?trevc',  DEFAULT_TYPES,    trevc),                                  &
     ('?tgevc',  DEFAULT_TYPES,    tgevc),                                  &
     ('?trsna',  DEFAULT_TYPES,    trsna),                                  &
     ('?hetrs',  COMPLEX_TYPES,    sytrs_hetrs),                            &
     ('?stev',  REAL_TYPES,       stev),                                    &
     ('?stevd',  REAL_TYPES,       stevd),                                 &
     ('?stevx',  REAL_TYPES,       stevx),                                 &
     ('?stevr',  REAL_TYPES,       stevr),                                 &
     ('?bdsvdx', REAL_TYPES,       bdsvdx),                                 &
     ('?steqr',  REAL_TYPES,       steqr),                                  &
     ('?stedc',  REAL_TYPES,       stedc),                                  &
('?pteqr',  REAL_TYPES,       pteqr),                                  &
     ('?sterf',  REAL_TYPES,       sterf),                                  &
     ('?syev',  REAL_TYPES,       syev_heev),                               &
     ('?syevx', REAL_TYPES,       syevx),                                   &
     ('?heev',  COMPLEX_TYPES,    syev_heev),                               &
     ('?sbev',  REAL_TYPES,       sbev_hbev),                               &
     ('?hbev',  COMPLEX_TYPES,    sbev_hbev),                               &
     ('?sbevx', REAL_TYPES,      hbevx),                                   &
     ('?hbevx', COMPLEX_TYPES,   hbevx),                                   &
     ('?sbgvx', REAL_TYPES,      hbgvx),                                   &
     ('?hbgvx', COMPLEX_TYPES,   hbgvx),                                   &
     ('?sbevd', REAL_TYPES,      hbevd),                                   &
     ('?hbevd', COMPLEX_TYPES,   hbevd),                                   &
     ('?sbgvd', REAL_TYPES,      hbgvd),                                   &
     ('?hbgvd', COMPLEX_TYPES,   hbgvd),                                   &
     ('?spev',  REAL_TYPES,       spev_hpev),                               &
     ('?hpev',  COMPLEX_TYPES,    spev_hpev),                               &
     ('?hpevx', COMPLEX_TYPES,   pevx),                                   &
     ('?spevx', REAL_TYPES,      pevx),                                   &
     ('?spgvx', REAL_TYPES,      pgvx),                                   &
     ('?hpgvx', COMPLEX_TYPES,   pgvx),                                   &
     ('?getrf', DEFAULT_TYPES,    getrf),                                   &
     ('?getf2', DEFAULT_TYPES,    getrf),                                   &
     ('?getri', DEFAULT_TYPES,    getri),                                   &
     ('?getrs', DEFAULT_TYPES,    getrs),                                   &
     ('?getc2', DEFAULT_TYPES,    getc2),                                   &
     ('?heevd', COMPLEX_TYPES,    heevd),                                   &
     ('?hpevd', COMPLEX_TYPES,   hpevd),                                   &
     ('?spevd', REAL_TYPES,      hpevd),                                   &
     ('?syevd', REAL_TYPES,    heevd),                                      &
     ('?heevr', COMPLEX_TYPES,    heevr),                                   &
     ('?syevr', REAL_TYPES,    heevr),                                      &
     ('?heevx', COMPLEX_TYPES,    heevx),                                   &
     ('?hegv',  COMPLEX_TYPES,    hegv),                                    &
     ('?sygvx', REAL_TYPES,      hegvx),                                   &
     ('?hegvx', COMPLEX_TYPES,   hegvx),                                   &
     ('?sygst', REAL_TYPES,      hegst),                                   &
     ('?hegst', COMPLEX_TYPES,   hegst),                                   &
     ('?sygvd',  REAL_TYPES,    hegvd),                                     &
     ('?hegvd',  COMPLEX_TYPES,    hegvd),                                 &
     ('?spgvd',  REAL_TYPES,     pgvd),                                     &
     ('?hpgvd',  COMPLEX_TYPES,  pgvd),                                     &
     ('?sbgv',  REAL_TYPES,      bgv),                                     &
     ('?hbgv',  COMPLEX_TYPES,   bgv),                                     &
     ('?spgv',  REAL_TYPES,    spgv_hpgv),                               &
     ('?hpgv',  COMPLEX_TYPES,    spgv_hpgv),                               &
     ('?spgst', REAL_TYPES,      pgst),                                   &
     ('?hpgst', COMPLEX_TYPES,   pgst),                                   &
     ('?sygv',  REAL_TYPES,    hegv),                                    &
     ('?hetrf', COMPLEX_TYPES,    hetrf),                                   &
     ('?hetri', COMPLEX_TYPES,    sytri_hetri),                             &
     ('?hecon', COMPLEX_TYPES,    sycon_hecon),                             &
     ('?org2r', REAL_TYPES,       org2r),                                   &
     ('?orgl2', REAL_TYPES,       org2r),                                   &
     ('?orgqr', REAL_TYPES,       orgqr),                                   &
     ('?orgtr', REAL_TYPES,       orgtr_ungtr),                             &
     ('?ormtr', REAL_TYPES,       ormtr_unmtr),                             &
     ('?orglq', REAL_TYPES,       orgqr),                                   &
     ('?orgql', REAL_TYPES,       orgqr),                                   &
     ('?orgr2', REAL_TYPES,       orgr2),                                   &
     ('?orgrq', REAL_TYPES,       orgqr),                                   &
     ('?ormqr', REAL_TYPES,       ormqr),                                   &
     ('?ormrq', REAL_TYPES,       ormrq),                                   &
     ('?ormrz', REAL_TYPES,       ormrz),                                   &
     ('?ormr3', REAL_TYPES,       ormr3),                                   &
     ('?ormlq', REAL_TYPES,       ormlq),                                   &
     ('?ormql', REAL_TYPES,       ormql),                                   &
     ('?orm2r', REAL_TYPES,       orm2r),                                   &
     ('?ormr2', REAL_TYPES,       ormr2),                                   &
     ('?pocon', DEFAULT_TYPES,    pocon),                                   &
     ('?ppcon', DEFAULT_TYPES,    ppcon),                                   &
     ('?potrf', DEFAULT_TYPES,    potrf_potri),                             &
     ('?potrf2', DEFAULT_TYPES,    potrf_potri),                            &
     ('?pbtf2', DEFAULT_TYPES,    pbtf2),                                   &
     ('?pbtrf', DEFAULT_TYPES,    pbtrf),                                   &
     ('?pbcon', DEFAULT_TYPES,    pbcon),                                   &
     ('?pbtrs', DEFAULT_TYPES,    pbtrs),                                   &
     ('?pbsv', DEFAULT_TYPES,    pbsv),                                     &
     ('?pbstf', DEFAULT_TYPES,   pbstf),                                    &
     ('?sbgst', REAL_TYPES,      bgst),                                    &
     ('?hbgst', COMPLEX_TYPES,   bgst),                                    &
     ('?pbsvx', DEFAULT_TYPES,   pbsvx),                                    &
     ('?gbtrf', DEFAULT_TYPES,    gbtrf),                                   &
     ('?gbtf2', DEFAULT_TYPES,    gbtrf),                                   &
     ('?gbcon', DEFAULT_TYPES,    gbcon),                                   &
     ('?gbtrs', DEFAULT_TYPES,    gbtrs),                                   &
     ('?gbbrd', DEFAULT_TYPES,    gbbrd),                                   &
     ('?gbsv', DEFAULT_TYPES,    gbsv),                                   &
     ('?gbsvx', DEFAULT_TYPES,   gbsvx),                                  &
     ('?gbrfs', DEFAULT_TYPES,   gbrfs),                                  &
     ('?gerfs', DEFAULT_TYPES,   gerfs),                                  &
     ('?potf2', DEFAULT_TYPES,    potrf_potri),                             &
     ('?pstrf', DEFAULT_TYPES,    pstrf),                                   &
     ('?pstf2', DEFAULT_TYPES,    pstrf),                                   &
     ('?potrs', DEFAULT_TYPES,    potrs),                                   &
     ('?porfs', DEFAULT_TYPES,    porfs),                                   &
     ('?potri', DEFAULT_TYPES,    potrf_potri),                             &
     ('?sytrf', REAL_TYPES,       sytrf),                                   &
     ('?sytf2', REAL_TYPES,       sytf2),                                   &
     ('?hetf2', COMPLEX_TYPES,    sytf2),                                   &
     ('?sytri', REAL_TYPES,       sytri_hetri),                             &
     ('?sytrd', REAL_TYPES,       sytrd_hetrd),                             &
     ('?hetrd', COMPLEX_TYPES,       sytrd_hetrd),                          &
     ('?sycon', REAL_TYPES,       sycon_hecon),                             &
     ('?trtrs', DEFAULT_TYPES,    trtrs),                                   &
     ('?trrfs', DEFAULT_TYPES,    trrfs),                                   &
     ('?tptrs', DEFAULT_TYPES,    tptrs),                                   &
     ('?tbtrs', DEFAULT_TYPES,    tbtrs),                                   &
     ('?tprfs', DEFAULT_TYPES,    tprfs),                                   &
     ('?tbrfs', DEFAULT_TYPES,    tbrfs),                                   &
     ('?tbcon', DEFAULT_TYPES,    tbcon),                                   &
     ('?tpcon', DEFAULT_TYPES,    tpcon),                                   &
     ('?gtrfs', DEFAULT_TYPES,    gtrfs),                                   &
     ('?trttp', DEFAULT_TYPES,    trttp_tpttr),                             &
     ('?tpttr', DEFAULT_TYPES,    trttp_tpttr),                             &
     ('?trcon', DEFAULT_TYPES,    trcon),                                   &
     ('?trtri', DEFAULT_TYPES,    trtri),                                   &
     ('?trti2', DEFAULT_TYPES,    trtri),                                   &
     ('?ung2r', COMPLEX_TYPES,    ung2r),                                   &
     ('?ungl2', COMPLEX_TYPES,    ung2r),                                   &
     ('?ungqr', COMPLEX_TYPES,    orgqr),                                   &
     ('?ungtr', COMPLEX_TYPES,    orgtr_ungtr),                             &
     ('?unmtr', COMPLEX_TYPES,    ormtr_unmtr),                             &
     ('?unglq', COMPLEX_TYPES,    orgqr),                                   &
     ('?ungql', COMPLEX_TYPES,    orgqr),                                   &
     ('?org2l', REAL_TYPES,       org2l),                                   &
     ('?ung2l', COMPLEX_TYPES,    org2l),                                   &
     ('?ungr2', COMPLEX_TYPES,    ungr2),                                   &
     ('?ungrq', COMPLEX_TYPES,    orgqr),                                   &
     ('?unmqr', COMPLEX_TYPES,    ormqr),                                   &
     ('?unmrq', COMPLEX_TYPES,    unmrq),                                   &
     ('?unmrz', COMPLEX_TYPES,    ormrz),                                   &
     ('?unmr3', COMPLEX_TYPES,    ormr3),                                   &
     ('?unmlq', COMPLEX_TYPES,    unmlq),                                   &
     ('?unmql', COMPLEX_TYPES,    unmql),                                   &
     ('?unm2r', COMPLEX_TYPES,    unm2r),                                   &
     ('?orm2l', REAL_TYPES,       orm2l),                                   &
     ('?unm2l', COMPLEX_TYPES,    orm2l),                                   &
     ('?orml2', REAL_TYPES,       orml2),                                   &
     ('?unml2', COMPLEX_TYPES,    orml2),                                   &
     ('?trexc', DEFAULT_TYPES,    trexc),                                   &
     ('?tgexc', DEFAULT_TYPES,    tgexc),                                   &
     ('?pprfs', DEFAULT_TYPES,    pprfs),                                   &
     ('?sprfs', REAL_TYPES,    hprfs),                                   &
     ('?hprfs', COMPLEX_TYPES, hprfs),                                   &
     ('?pbrfs', DEFAULT_TYPES, pbrfs),                                   &
     ('?unmr2', COMPLEX_TYPES,    unmr2),                                   &
]
#:set _modname = lambda name: name.replace('?','')

 #:for name, supported_types, code in _COLLECT
  program test_${_modname(name)}$
  use iso_fortran_env
  use mfi_lapack
  #:set f77_names = ', '.join([prefix(pfx, name) for pfx in supported_types])
  use f77_lapack, only: ${f77_names}$
  implicit none
  $:test_run_lapack(name, supported_types)
  contains
  $:fmt_time_fn()
  $:test_implement(name, supported_types, code)

  #:include "test/assert.inc"

  end program


#:endfor

 #:for name, supported_types, code in _COLLECT
  program test_${_modname(name)}$_gpu
  use iso_fortran_env
  use mfi_lapack
  #:set f77_names = ', '.join([prefix(pfx, name) for pfx in supported_types])
  use f77_lapack, only: ${f77_names}$
  implicit none
  $:test_run_lapack_gpu(name, supported_types)
  contains
  $:fmt_time_fn()
  $:test_implement_gpu(name, supported_types, code)

  #:include "test/assert.inc"

  end program


#:endfor
