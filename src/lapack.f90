!> Modern fortran interfaces for LAPACK
module mfi_lapack
use iso_fortran_env
use f77_lapack
implicit none

!> Generic modern interface for GEQP3.
!> Supports s, d, c, z.
!> See also:
!> [[f77_geqp3:sgeqp3]], [[f77_geqp3:dgeqp3]], [[f77_geqp3:cgeqp3]], [[f77_geqp3:zgeqp3]].
interface mfi_geqp3
    module procedure :: mfi_sgeqp3
    module procedure :: mfi_dgeqp3
    module procedure :: mfi_cgeqp3
    module procedure :: mfi_zgeqp3
end interface
!> Generic modern interface for GEQR2.
!> Supports s, d, c, z.
!> See also:
!> [[f77_geqr2:sgeqr2]], [[f77_geqr2:dgeqr2]], [[f77_geqr2:cgeqr2]], [[f77_geqr2:zgeqr2]].
interface mfi_geqr2
    module procedure :: mfi_sgeqr2
    module procedure :: mfi_dgeqr2
    module procedure :: mfi_cgeqr2
    module procedure :: mfi_zgeqr2
end interface
!> Generic modern interface for LARTG.
!> Supports s, d, c, z.
!> See also:
!> [[f77_lartg:slartg]], [[f77_lartg:dlartg]], [[f77_lartg:clartg]], [[f77_lartg:zlartg]].
interface mfi_lartg
    module procedure :: mfi_slartg
    module procedure :: mfi_dlartg
    module procedure :: mfi_clartg
    module procedure :: mfi_zlartg
end interface
!> Generic modern interface for GERQ2.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gerq2:sgerq2]], [[f77_gerq2:dgerq2]], [[f77_gerq2:cgerq2]], [[f77_gerq2:zgerq2]].
interface mfi_gerq2
    module procedure :: mfi_sgerq2
    module procedure :: mfi_dgerq2
    module procedure :: mfi_cgerq2
    module procedure :: mfi_zgerq2
end interface
!> Generic modern interface for GELQF.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gelqf:sgelqf]], [[f77_gelqf:dgelqf]], [[f77_gelqf:cgelqf]], [[f77_gelqf:zgelqf]].
interface mfi_gelqf
    module procedure :: mfi_sgelqf
    module procedure :: mfi_dgelqf
    module procedure :: mfi_cgelqf
    module procedure :: mfi_zgelqf
end interface
!> Generic modern interface for GEQLF.
!> Supports s, d, c, z.
!> See also:
!> [[f77_geqlf:sgeqlf]], [[f77_geqlf:dgeqlf]], [[f77_geqlf:cgeqlf]], [[f77_geqlf:zgeqlf]].
interface mfi_geqlf
    module procedure :: mfi_sgeqlf
    module procedure :: mfi_dgeqlf
    module procedure :: mfi_cgeqlf
    module procedure :: mfi_zgeqlf
end interface
!> Generic modern interface for GEQRF.
!> Supports s, d, c, z.
!> See also:
!> [[f77_geqrf:sgeqrf]], [[f77_geqrf:dgeqrf]], [[f77_geqrf:cgeqrf]], [[f77_geqrf:zgeqrf]].
interface mfi_geqrf
    module procedure :: mfi_sgeqrf
    module procedure :: mfi_dgeqrf
    module procedure :: mfi_cgeqrf
    module procedure :: mfi_zgeqrf
end interface
!> Generic modern interface for GERQF.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gerqf:sgerqf]], [[f77_gerqf:dgerqf]], [[f77_gerqf:cgerqf]], [[f77_gerqf:zgerqf]].
interface mfi_gerqf
    module procedure :: mfi_sgerqf
    module procedure :: mfi_dgerqf
    module procedure :: mfi_cgerqf
    module procedure :: mfi_zgerqf
end interface
!> Generic modern interface for GETRF.
!> Supports s, d, c, z.
!> See also:
!> [[f77_getrf:sgetrf]], [[f77_getrf:dgetrf]], [[f77_getrf:cgetrf]], [[f77_getrf:zgetrf]].
interface mfi_getrf
    module procedure :: mfi_sgetrf
    module procedure :: mfi_dgetrf
    module procedure :: mfi_cgetrf
    module procedure :: mfi_zgetrf
end interface
!> Generic modern interface for GETF2.
!> Supports s, d, c, z.
!> See also:
!> [[f77_getf2:sgetf2]], [[f77_getf2:dgetf2]], [[f77_getf2:cgetf2]], [[f77_getf2:zgetf2]].
interface mfi_getf2
    module procedure :: mfi_sgetf2
    module procedure :: mfi_dgetf2
    module procedure :: mfi_cgetf2
    module procedure :: mfi_zgetf2
end interface
!> Generic modern interface for GETRI.
!> Supports s, d, c, z.
!> See also:
!> [[f77_getri:sgetri]], [[f77_getri:dgetri]], [[f77_getri:cgetri]], [[f77_getri:zgetri]].
interface mfi_getri
    module procedure :: mfi_sgetri
    module procedure :: mfi_dgetri
    module procedure :: mfi_cgetri
    module procedure :: mfi_zgetri
end interface
!> Generic modern interface for GETRS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_getrs:sgetrs]], [[f77_getrs:dgetrs]], [[f77_getrs:cgetrs]], [[f77_getrs:zgetrs]].
interface mfi_getrs
    module procedure :: mfi_sgetrs
    module procedure :: mfi_dgetrs
    module procedure :: mfi_cgetrs
    module procedure :: mfi_zgetrs
end interface
!> Generic modern interface for HETRF.
!> Supports c, z.
!> See also:
!> [[f77_hetrf:chetrf]], [[f77_hetrf:zhetrf]].
interface mfi_hetrf
    module procedure :: mfi_chetrf
    module procedure :: mfi_zhetrf
end interface
!> Generic modern interface for HEGV.
!> Supports c, z.
!> See also:
!> [[f77_hegv:chegv]], [[f77_hegv:zhegv]].
interface mfi_hegv
    module procedure :: mfi_chegv
    module procedure :: mfi_zhegv
end interface
!> Generic modern interface for HEEVD.
!> Supports c, z.
!> See also:
!> [[f77_heevd:cheevd]], [[f77_heevd:zheevd]].
interface mfi_heevd
    module procedure :: mfi_cheevd
    module procedure :: mfi_zheevd
end interface
!> Generic modern interface for HEEVR.
!> Supports c, z.
!> See also:
!> [[f77_heevr:cheevr]], [[f77_heevr:zheevr]].
interface mfi_heevr
    module procedure :: mfi_cheevr
    module procedure :: mfi_zheevr
end interface
!> Generic modern interface for HEEVX.
!> Supports c, z.
!> See also:
!> [[f77_heevx:cheevx]], [[f77_heevx:zheevx]].
interface mfi_heevx
    module procedure :: mfi_cheevx
    module procedure :: mfi_zheevx
end interface
!> Generic modern interface for GELS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gels:sgels]], [[f77_gels:dgels]], [[f77_gels:cgels]], [[f77_gels:zgels]].
interface mfi_gels
    module procedure :: mfi_sgels
    module procedure :: mfi_dgels
    module procedure :: mfi_cgels
    module procedure :: mfi_zgels
end interface
!> Generic modern interface for GELSS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gelss:sgelss]], [[f77_gelss:dgelss]], [[f77_gelss:cgelss]], [[f77_gelss:zgelss]].
interface mfi_gelss
    module procedure :: mfi_sgelss
    module procedure :: mfi_dgelss
    module procedure :: mfi_cgelss
    module procedure :: mfi_zgelss
end interface
!> Generic modern interface for GELST.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gelst:sgelst]], [[f77_gelst:dgelst]], [[f77_gelst:cgelst]], [[f77_gelst:zgelst]].
interface mfi_gelst
    module procedure :: mfi_sgelst
    module procedure :: mfi_dgelst
    module procedure :: mfi_cgelst
    module procedure :: mfi_zgelst
end interface
!> Generic modern interface for GETSLS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_getsls:sgetsls]], [[f77_getsls:dgetsls]], [[f77_getsls:cgetsls]], [[f77_getsls:zgetsls]].
interface mfi_getsls
    module procedure :: mfi_sgetsls
    module procedure :: mfi_dgetsls
    module procedure :: mfi_cgetsls
    module procedure :: mfi_zgetsls
end interface
!> Generic modern interface for GELSY.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gelsy:sgelsy]], [[f77_gelsy:dgelsy]], [[f77_gelsy:cgelsy]], [[f77_gelsy:zgelsy]].
interface mfi_gelsy
    module procedure :: mfi_sgelsy
    module procedure :: mfi_dgelsy
    module procedure :: mfi_cgelsy
    module procedure :: mfi_zgelsy
end interface
!> Generic modern interface for GGLSE.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gglse:sgglse]], [[f77_gglse:dgglse]], [[f77_gglse:cgglse]], [[f77_gglse:zgglse]].
interface mfi_gglse
    module procedure :: mfi_sgglse
    module procedure :: mfi_dgglse
    module procedure :: mfi_cgglse
    module procedure :: mfi_zgglse
end interface
!> Generic modern interface for GGGLM.
!> Supports s, d, c, z.
!> See also:
!> [[f77_ggglm:sggglm]], [[f77_ggglm:dggglm]], [[f77_ggglm:cggglm]], [[f77_ggglm:zggglm]].
interface mfi_ggglm
    module procedure :: mfi_sggglm
    module procedure :: mfi_dggglm
    module procedure :: mfi_cggglm
    module procedure :: mfi_zggglm
end interface
!> Generic modern interface for GEEV.
!> Supports s, d, c, z.
!> See also:
!> [[f77_geev:sgeev]], [[f77_geev:dgeev]], [[f77_geev:cgeev]], [[f77_geev:zgeev]].
interface mfi_geev
    module procedure :: mfi_sgeev
    module procedure :: mfi_dgeev
    module procedure :: mfi_cgeev
    module procedure :: mfi_zgeev
end interface
!> Generic modern interface for GGEV.
!> Supports s, d, c, z.
!> See also:
!> [[f77_ggev:sggev]], [[f77_ggev:dggev]], [[f77_ggev:cggev]], [[f77_ggev:zggev]].
interface mfi_ggev
    module procedure :: mfi_sggev
    module procedure :: mfi_dggev
    module procedure :: mfi_cggev
    module procedure :: mfi_zggev
end interface
!> Generic modern interface for GESDD.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gesdd:sgesdd]], [[f77_gesdd:dgesdd]], [[f77_gesdd:cgesdd]], [[f77_gesdd:zgesdd]].
interface mfi_gesdd
    module procedure :: mfi_sgesdd
    module procedure :: mfi_dgesdd
    module procedure :: mfi_cgesdd
    module procedure :: mfi_zgesdd
end interface
!> Generic modern interface for GESVD.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gesvd:sgesvd]], [[f77_gesvd:dgesvd]], [[f77_gesvd:cgesvd]], [[f77_gesvd:zgesvd]].
interface mfi_gesvd
    module procedure :: mfi_sgesvd
    module procedure :: mfi_dgesvd
    module procedure :: mfi_cgesvd
    module procedure :: mfi_zgesvd
end interface
!> Generic modern interface for ORGQR.
!> Supports s, d.
!> See also:
!> [[f77_orgqr:sorgqr]], [[f77_orgqr:dorgqr]].
interface mfi_orgqr
    module procedure :: mfi_sorgqr
    module procedure :: mfi_dorgqr
end interface
!> Generic modern interface for ORGLQ.
!> Supports s, d.
!> See also:
!> [[f77_orglq:sorglq]], [[f77_orglq:dorglq]].
interface mfi_orglq
    module procedure :: mfi_sorglq
    module procedure :: mfi_dorglq
end interface
!> Generic modern interface for ORGQL.
!> Supports s, d.
!> See also:
!> [[f77_orgql:sorgql]], [[f77_orgql:dorgql]].
interface mfi_orgql
    module procedure :: mfi_sorgql
    module procedure :: mfi_dorgql
end interface
!> Generic modern interface for ORGRQ.
!> Supports s, d.
!> See also:
!> [[f77_orgrq:sorgrq]], [[f77_orgrq:dorgrq]].
interface mfi_orgrq
    module procedure :: mfi_sorgrq
    module procedure :: mfi_dorgrq
end interface
!> Generic modern interface for UNGQR.
!> Supports c, z.
!> See also:
!> [[f77_ungqr:cungqr]], [[f77_ungqr:zungqr]].
interface mfi_ungqr
    module procedure :: mfi_cungqr
    module procedure :: mfi_zungqr
end interface
!> Generic modern interface for UNGLQ.
!> Supports c, z.
!> See also:
!> [[f77_unglq:cunglq]], [[f77_unglq:zunglq]].
interface mfi_unglq
    module procedure :: mfi_cunglq
    module procedure :: mfi_zunglq
end interface
!> Generic modern interface for UNGQL.
!> Supports c, z.
!> See also:
!> [[f77_ungql:cungql]], [[f77_ungql:zungql]].
interface mfi_ungql
    module procedure :: mfi_cungql
    module procedure :: mfi_zungql
end interface
!> Generic modern interface for UNGRQ.
!> Supports c, z.
!> See also:
!> [[f77_ungrq:cungrq]], [[f77_ungrq:zungrq]].
interface mfi_ungrq
    module procedure :: mfi_cungrq
    module procedure :: mfi_zungrq
end interface
!> Generic modern interface for ORMQR.
!> Supports s, d.
!> See also:
!> [[f77_ormqr:sormqr]], [[f77_ormqr:dormqr]].
interface mfi_ormqr
    module procedure :: mfi_sormqr
    module procedure :: mfi_dormqr
end interface
!> Generic modern interface for ORMRQ.
!> Supports s, d.
!> See also:
!> [[f77_ormrq:sormrq]], [[f77_ormrq:dormrq]].
interface mfi_ormrq
    module procedure :: mfi_sormrq
    module procedure :: mfi_dormrq
end interface
!> Generic modern interface for UNMQR.
!> Supports c, z.
!> See also:
!> [[f77_unmqr:cunmqr]], [[f77_unmqr:zunmqr]].
interface mfi_unmqr
    module procedure :: mfi_cunmqr
    module procedure :: mfi_zunmqr
end interface
!> Generic modern interface for UNMRQ.
!> Supports c, z.
!> See also:
!> [[f77_unmrq:cunmrq]], [[f77_unmrq:zunmrq]].
interface mfi_unmrq
    module procedure :: mfi_cunmrq
    module procedure :: mfi_zunmrq
end interface
!> Generic modern interface for ORG2R.
!> Supports s, d.
!> See also:
!> [[f77_org2r:sorg2r]], [[f77_org2r:dorg2r]].
interface mfi_org2r
    module procedure :: mfi_sorg2r
    module procedure :: mfi_dorg2r
end interface
!> Generic modern interface for UNG2R.
!> Supports c, z.
!> See also:
!> [[f77_ung2r:cung2r]], [[f77_ung2r:zung2r]].
interface mfi_ung2r
    module procedure :: mfi_cung2r
    module procedure :: mfi_zung2r
end interface
!> Generic modern interface for ORM2R.
!> Supports s, d.
!> See also:
!> [[f77_orm2r:sorm2r]], [[f77_orm2r:dorm2r]].
interface mfi_orm2r
    module procedure :: mfi_sorm2r
    module procedure :: mfi_dorm2r
end interface
!> Generic modern interface for UNM2R.
!> Supports c, z.
!> See also:
!> [[f77_unm2r:cunm2r]], [[f77_unm2r:zunm2r]].
interface mfi_unm2r
    module procedure :: mfi_cunm2r
    module procedure :: mfi_zunm2r
end interface
!> Generic modern interface for ORGR2.
!> Supports s, d.
!> See also:
!> [[f77_orgr2:sorgr2]], [[f77_orgr2:dorgr2]].
interface mfi_orgr2
    module procedure :: mfi_sorgr2
    module procedure :: mfi_dorgr2
end interface
!> Generic modern interface for UNGR2.
!> Supports c, z.
!> See also:
!> [[f77_ungr2:cungr2]], [[f77_ungr2:zungr2]].
interface mfi_ungr2
    module procedure :: mfi_cungr2
    module procedure :: mfi_zungr2
end interface
!> Generic modern interface for ORMR2.
!> Supports s, d.
!> See also:
!> [[f77_ormr2:sormr2]], [[f77_ormr2:dormr2]].
interface mfi_ormr2
    module procedure :: mfi_sormr2
    module procedure :: mfi_dormr2
end interface
!> Generic modern interface for UNMR2.
!> Supports c, z.
!> See also:
!> [[f77_unmr2:cunmr2]], [[f77_unmr2:zunmr2]].
interface mfi_unmr2
    module procedure :: mfi_cunmr2
    module procedure :: mfi_zunmr2
end interface
!> Generic modern interface for POTRF.
!> Supports s, d, c, z.
!> See also:
!> [[f77_potrf:spotrf]], [[f77_potrf:dpotrf]], [[f77_potrf:cpotrf]], [[f77_potrf:zpotrf]].
interface mfi_potrf
    module procedure :: mfi_spotrf
    module procedure :: mfi_dpotrf
    module procedure :: mfi_cpotrf
    module procedure :: mfi_zpotrf
end interface
!> Generic modern interface for PBTRF.
!> Supports s, d, c, z.
!> See also:
!> [[f77_pbtrf:spbtrf]], [[f77_pbtrf:dpbtrf]], [[f77_pbtrf:cpbtrf]], [[f77_pbtrf:zpbtrf]].
interface mfi_pbtrf
    module procedure :: mfi_spbtrf
    module procedure :: mfi_dpbtrf
    module procedure :: mfi_cpbtrf
    module procedure :: mfi_zpbtrf
end interface
!> Generic modern interface for PBTRS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_pbtrs:spbtrs]], [[f77_pbtrs:dpbtrs]], [[f77_pbtrs:cpbtrs]], [[f77_pbtrs:zpbtrs]].
interface mfi_pbtrs
    module procedure :: mfi_spbtrs
    module procedure :: mfi_dpbtrs
    module procedure :: mfi_cpbtrs
    module procedure :: mfi_zpbtrs
end interface
!> Generic modern interface for PBSV.
!> Supports s, d, c, z.
!> See also:
!> [[f77_pbsv:spbsv]], [[f77_pbsv:dpbsv]], [[f77_pbsv:cpbsv]], [[f77_pbsv:zpbsv]].
interface mfi_pbsv
    module procedure :: mfi_spbsv
    module procedure :: mfi_dpbsv
    module procedure :: mfi_cpbsv
    module procedure :: mfi_zpbsv
end interface
!> Generic modern interface for GBTRF.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gbtrf:sgbtrf]], [[f77_gbtrf:dgbtrf]], [[f77_gbtrf:cgbtrf]], [[f77_gbtrf:zgbtrf]].
interface mfi_gbtrf
    module procedure :: mfi_sgbtrf
    module procedure :: mfi_dgbtrf
    module procedure :: mfi_cgbtrf
    module procedure :: mfi_zgbtrf
end interface
!> Generic modern interface for GBTRS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gbtrs:sgbtrs]], [[f77_gbtrs:dgbtrs]], [[f77_gbtrs:cgbtrs]], [[f77_gbtrs:zgbtrs]].
interface mfi_gbtrs
    module procedure :: mfi_sgbtrs
    module procedure :: mfi_dgbtrs
    module procedure :: mfi_cgbtrs
    module procedure :: mfi_zgbtrs
end interface
!> Generic modern interface for GBSV.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gbsv:sgbsv]], [[f77_gbsv:dgbsv]], [[f77_gbsv:cgbsv]], [[f77_gbsv:zgbsv]].
interface mfi_gbsv
    module procedure :: mfi_sgbsv
    module procedure :: mfi_dgbsv
    module procedure :: mfi_cgbsv
    module procedure :: mfi_zgbsv
end interface
!> Generic modern interface for POTF2.
!> Supports s, d, c, z.
!> See also:
!> [[f77_potf2:spotf2]], [[f77_potf2:dpotf2]], [[f77_potf2:cpotf2]], [[f77_potf2:zpotf2]].
interface mfi_potf2
    module procedure :: mfi_spotf2
    module procedure :: mfi_dpotf2
    module procedure :: mfi_cpotf2
    module procedure :: mfi_zpotf2
end interface
!> Generic modern interface for PSTRF.
!> Supports s, d, c, z.
!> See also:
!> [[f77_pstrf:spstrf]], [[f77_pstrf:dpstrf]], [[f77_pstrf:cpstrf]], [[f77_pstrf:zpstrf]].
interface mfi_pstrf
    module procedure :: mfi_spstrf
    module procedure :: mfi_dpstrf
    module procedure :: mfi_cpstrf
    module procedure :: mfi_zpstrf
end interface
!> Generic modern interface for POTRI.
!> Supports s, d, c, z.
!> See also:
!> [[f77_potri:spotri]], [[f77_potri:dpotri]], [[f77_potri:cpotri]], [[f77_potri:zpotri]].
interface mfi_potri
    module procedure :: mfi_spotri
    module procedure :: mfi_dpotri
    module procedure :: mfi_cpotri
    module procedure :: mfi_zpotri
end interface
!> Generic modern interface for POTRS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_potrs:spotrs]], [[f77_potrs:dpotrs]], [[f77_potrs:cpotrs]], [[f77_potrs:zpotrs]].
interface mfi_potrs
    module procedure :: mfi_spotrs
    module procedure :: mfi_dpotrs
    module procedure :: mfi_cpotrs
    module procedure :: mfi_zpotrs
end interface
!> Generic modern interface for POCON.
!> Supports s, d, c, z.
!> See also:
!> [[f77_pocon:spocon]], [[f77_pocon:dpocon]], [[f77_pocon:cpocon]], [[f77_pocon:zpocon]].
interface mfi_pocon
    module procedure :: mfi_spocon
    module procedure :: mfi_dpocon
    module procedure :: mfi_cpocon
    module procedure :: mfi_zpocon
end interface
!> Generic modern interface for TRTRS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_trtrs:strtrs]], [[f77_trtrs:dtrtrs]], [[f77_trtrs:ctrtrs]], [[f77_trtrs:ztrtrs]].
interface mfi_trtrs
    module procedure :: mfi_strtrs
    module procedure :: mfi_dtrtrs
    module procedure :: mfi_ctrtrs
    module procedure :: mfi_ztrtrs
end interface
!> Generic modern interface for TRCON.
!> Supports s, d, c, z.
!> See also:
!> [[f77_trcon:strcon]], [[f77_trcon:dtrcon]], [[f77_trcon:ctrcon]], [[f77_trcon:ztrcon]].
interface mfi_trcon
    module procedure :: mfi_strcon
    module procedure :: mfi_dtrcon
    module procedure :: mfi_ctrcon
    module procedure :: mfi_ztrcon
end interface
!> Generic modern interface for TRTRI.
!> Supports s, d, c, z.
!> See also:
!> [[f77_trtri:strtri]], [[f77_trtri:dtrtri]], [[f77_trtri:ctrtri]], [[f77_trtri:ztrtri]].
interface mfi_trtri
    module procedure :: mfi_strtri
    module procedure :: mfi_dtrtri
    module procedure :: mfi_ctrtri
    module procedure :: mfi_ztrtri
end interface
!> Generic modern interface for TRTI2.
!> Supports s, d, c, z.
!> See also:
!> [[f77_trti2:strti2]], [[f77_trti2:dtrti2]], [[f77_trti2:ctrti2]], [[f77_trti2:ztrti2]].
interface mfi_trti2
    module procedure :: mfi_strti2
    module procedure :: mfi_dtrti2
    module procedure :: mfi_ctrti2
    module procedure :: mfi_ztrti2
end interface
!> Generic modern interface for SYTRF.
!> Supports s, d.
!> See also:
!> [[f77_sytrf:ssytrf]], [[f77_sytrf:dsytrf]].
interface mfi_sytrf
    module procedure :: mfi_ssytrf
    module procedure :: mfi_dsytrf
end interface
!> Generic modern interface for GECON.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gecon:sgecon]], [[f77_gecon:dgecon]], [[f77_gecon:cgecon]], [[f77_gecon:zgecon]].
interface mfi_gecon
    module procedure :: mfi_sgecon
    module procedure :: mfi_dgecon
    module procedure :: mfi_cgecon
    module procedure :: mfi_zgecon
end interface
!> Generic modern interface for GESV.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gesv:sgesv]], [[f77_gesv:dgesv]], [[f77_gesv:cgesv]], [[f77_gesv:zgesv]].
interface mfi_gesv
    module procedure :: mfi_sgesv
    module procedure :: mfi_dgesv
    module procedure :: mfi_cgesv
    module procedure :: mfi_zgesv
end interface
!> Generic modern interface for GTSV.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gtsv:sgtsv]], [[f77_gtsv:dgtsv]], [[f77_gtsv:cgtsv]], [[f77_gtsv:zgtsv]].
interface mfi_gtsv
    module procedure :: mfi_sgtsv
    module procedure :: mfi_dgtsv
    module procedure :: mfi_cgtsv
    module procedure :: mfi_zgtsv
end interface
!> Generic modern interface for GTTRF.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gttrf:sgttrf]], [[f77_gttrf:dgttrf]], [[f77_gttrf:cgttrf]], [[f77_gttrf:zgttrf]].
interface mfi_gttrf
    module procedure :: mfi_sgttrf
    module procedure :: mfi_dgttrf
    module procedure :: mfi_cgttrf
    module procedure :: mfi_zgttrf
end interface
!> Generic modern interface for GTTRS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_gttrs:sgttrs]], [[f77_gttrs:dgttrs]], [[f77_gttrs:cgttrs]], [[f77_gttrs:zgttrs]].
interface mfi_gttrs
    module procedure :: mfi_sgttrs
    module procedure :: mfi_dgttrs
    module procedure :: mfi_cgttrs
    module procedure :: mfi_zgttrs
end interface
!> Generic modern interface for HESV.
!> Supports c, z.
!> See also:
!> [[f77_hesv:chesv]], [[f77_hesv:zhesv]].
interface mfi_hesv
    module procedure :: mfi_chesv
    module procedure :: mfi_zhesv
end interface
!> Generic modern interface for POSV.
!> Supports s, d, c, z.
!> See also:
!> [[f77_posv:sposv]], [[f77_posv:dposv]], [[f77_posv:cposv]], [[f77_posv:zposv]].
interface mfi_posv
    module procedure :: mfi_sposv
    module procedure :: mfi_dposv
    module procedure :: mfi_cposv
    module procedure :: mfi_zposv
end interface
!> Generic modern interface for PPSV.
!> Supports s, d, c, z.
!> See also:
!> [[f77_ppsv:sppsv]], [[f77_ppsv:dppsv]], [[f77_ppsv:cppsv]], [[f77_ppsv:zppsv]].
interface mfi_ppsv
    module procedure :: mfi_sppsv
    module procedure :: mfi_dppsv
    module procedure :: mfi_cppsv
    module procedure :: mfi_zppsv
end interface
!> Generic modern interface for SPSV.
!> Supports s, d, c, z.
!> See also:
!> [[f77_spsv:sspsv]], [[f77_spsv:dspsv]], [[f77_spsv:cspsv]], [[f77_spsv:zspsv]].
interface mfi_spsv
    module procedure :: mfi_sspsv
    module procedure :: mfi_dspsv
    module procedure :: mfi_cspsv
    module procedure :: mfi_zspsv
end interface
!> Generic modern interface for PTSV.
!> Supports s, d, c, z.
!> See also:
!> [[f77_ptsv:sptsv]], [[f77_ptsv:dptsv]], [[f77_ptsv:cptsv]], [[f77_ptsv:zptsv]].
interface mfi_ptsv
    module procedure :: mfi_sptsv
    module procedure :: mfi_dptsv
    module procedure :: mfi_cptsv
    module procedure :: mfi_zptsv
end interface
!> Generic modern interface for PTTRF.
!> Supports s, d, c, z.
!> See also:
!> [[f77_pttrf:spttrf]], [[f77_pttrf:dpttrf]], [[f77_pttrf:cpttrf]], [[f77_pttrf:zpttrf]].
interface mfi_pttrf
    module procedure :: mfi_spttrf
    module procedure :: mfi_dpttrf
    module procedure :: mfi_cpttrf
    module procedure :: mfi_zpttrf
end interface
!> Generic modern interface for PTTRS.
!> Supports s, d, c, z.
!> See also:
!> [[f77_pttrs:spttrs]], [[f77_pttrs:dpttrs]], [[f77_pttrs:cpttrs]], [[f77_pttrs:zpttrs]].
interface mfi_pttrs
    module procedure :: mfi_spttrs
    module procedure :: mfi_dpttrs
    module procedure :: mfi_cpttrs
    module procedure :: mfi_zpttrs
end interface
!> Generic modern interface for SYSV.
!> Supports s, d, c, z.
!> See also:
!> [[f77_sysv:ssysv]], [[f77_sysv:dsysv]], [[f77_sysv:csysv]], [[f77_sysv:zsysv]].
interface mfi_sysv
    module procedure :: mfi_ssysv
    module procedure :: mfi_dsysv
    module procedure :: mfi_csysv
    module procedure :: mfi_zsysv
end interface
!> Generic modern interface for STEV.
!> Supports s, d.
!> See also:
!> [[f77_stev:sstev]], [[f77_stev:dstev]].
interface mfi_stev
    module procedure :: mfi_sstev
    module procedure :: mfi_dstev
end interface
!> Generic modern interface for SYEV.
!> Supports s, d.
!> See also:
!> [[f77_syev:ssyev]], [[f77_syev:dsyev]].
interface mfi_syev
    module procedure :: mfi_ssyev
    module procedure :: mfi_dsyev
end interface
!> Generic modern interface for HEEV.
!> Supports c, z.
!> See also:
!> [[f77_heev:cheev]], [[f77_heev:zheev]].
interface mfi_heev
    module procedure :: mfi_cheev
    module procedure :: mfi_zheev
end interface
!> Generic modern interface for SBEV.
!> Supports s, d.
!> See also:
!> [[f77_sbev:ssbev]], [[f77_sbev:dsbev]].
interface mfi_sbev
    module procedure :: mfi_ssbev
    module procedure :: mfi_dsbev
end interface
!> Generic modern interface for HBEV.
!> Supports c, z.
!> See also:
!> [[f77_hbev:chbev]], [[f77_hbev:zhbev]].
interface mfi_hbev
    module procedure :: mfi_chbev
    module procedure :: mfi_zhbev
end interface
!> Generic modern interface for SPEV.
!> Supports s, d.
!> See also:
!> [[f77_spev:sspev]], [[f77_spev:dspev]].
interface mfi_spev
    module procedure :: mfi_sspev
    module procedure :: mfi_dspev
end interface
!> Generic modern interface for HPEV.
!> Supports c, z.
!> See also:
!> [[f77_hpev:chpev]], [[f77_hpev:zhpev]].
interface mfi_hpev
    module procedure :: mfi_chpev
    module procedure :: mfi_zhpev
end interface

contains

!> Modern interface for [[f77_geqp3:f77_geqp3]].
!> See also: [[mfi_geqp3]], [[f77_geqp3]].
!> Computes a QR factorization with column pivoting:
!> \( A P = Q R \). `jpvt` holds the pivot indices (on entry a nonzero
!> entry pins that column; zero lets LAPACK choose) and `tau` the
!> Householder scalars. Both are optional: `jpvt` is allocated and zeroed
!> when absent, `tau` is allocated internally when absent. On exit `jpvt`
!> contains the permutation such that \( A P = Q R \).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_sgeqp3(a, jpvt, tau, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    integer, intent(inout), optional, target :: jpvt(:)
    real(REAL32), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    integer, pointer :: local_jpvt(:)
    real(REAL32), pointer :: local_tau(:), work(:)
    real(REAL32) :: s_work(1)
    local_jpvt => null()
    local_tau => null()
    work => null()
    m = size(a,1)
    n = size(a,2)
    lda = max(1,size(a,1))
    local_info = 0
    allocation_status = 0
    if (present(jpvt)) then
        if (size(jpvt) < n) then
            local_info = -1001
            goto 404
        end if
        local_jpvt => jpvt
    else
        allocate(local_jpvt(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        local_jpvt = 0
    end if
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_geqp3(m, n, a, lda, local_jpvt, local_tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_geqp3(m, n, a, lda, local_jpvt, local_tau, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(jpvt) .and. associated(local_jpvt)) &
        deallocate(local_jpvt, stat=deallocation_status)
    if (.not. present(tau) .and. associated(local_tau)) &
        deallocate(local_tau, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geqp3', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geqp3:f77_geqp3]].
!> See also: [[mfi_geqp3]], [[f77_geqp3]].
!> Computes a QR factorization with column pivoting:
!> \( A P = Q R \). `jpvt` holds the pivot indices (on entry a nonzero
!> entry pins that column; zero lets LAPACK choose) and `tau` the
!> Householder scalars. Both are optional: `jpvt` is allocated and zeroed
!> when absent, `tau` is allocated internally when absent. On exit `jpvt`
!> contains the permutation such that \( A P = Q R \).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_dgeqp3(a, jpvt, tau, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    integer, intent(inout), optional, target :: jpvt(:)
    real(REAL64), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    integer, pointer :: local_jpvt(:)
    real(REAL64), pointer :: local_tau(:), work(:)
    real(REAL64) :: s_work(1)
    local_jpvt => null()
    local_tau => null()
    work => null()
    m = size(a,1)
    n = size(a,2)
    lda = max(1,size(a,1))
    local_info = 0
    allocation_status = 0
    if (present(jpvt)) then
        if (size(jpvt) < n) then
            local_info = -1001
            goto 404
        end if
        local_jpvt => jpvt
    else
        allocate(local_jpvt(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        local_jpvt = 0
    end if
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_geqp3(m, n, a, lda, local_jpvt, local_tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_geqp3(m, n, a, lda, local_jpvt, local_tau, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(jpvt) .and. associated(local_jpvt)) &
        deallocate(local_jpvt, stat=deallocation_status)
    if (.not. present(tau) .and. associated(local_tau)) &
        deallocate(local_tau, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geqp3', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geqp3:f77_geqp3]].
!> See also: [[mfi_geqp3]], [[f77_geqp3]].
!> Computes a QR factorization with column pivoting:
!> \( A P = Q R \). `jpvt` holds the pivot indices (on entry a nonzero
!> entry pins that column; zero lets LAPACK choose) and `tau` the
!> Householder scalars. Both are optional: `jpvt` is allocated and zeroed
!> when absent, `tau` is allocated internally when absent. On exit `jpvt`
!> contains the permutation such that \( A P = Q R \).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_cgeqp3(a, jpvt, tau, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    integer, intent(inout), optional, target :: jpvt(:)
    complex(REAL32), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    integer, pointer :: local_jpvt(:)
    complex(REAL32), pointer :: local_tau(:), work(:)
    real(REAL32), pointer :: rwork(:)
    complex(REAL32) :: s_work(1)
    local_jpvt => null()
    local_tau => null()
    work => null()
    rwork => null()
    m = size(a,1)
    n = size(a,2)
    lda = max(1,size(a,1))
    local_info = 0
    allocation_status = 0
    if (present(jpvt)) then
        if (size(jpvt) < n) then
            local_info = -1001
            goto 404
        end if
        local_jpvt => jpvt
    else
        allocate(local_jpvt(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        local_jpvt = 0
    end if
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    ! Retrieve work array size
    allocate(rwork(max(1,2*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    lwork = -1
    call f77_geqp3(m, n, a, lda, local_jpvt, local_tau, s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_geqp3(m, n, a, lda, local_jpvt, local_tau, work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(jpvt) .and. associated(local_jpvt)) &
        deallocate(local_jpvt, stat=deallocation_status)
    if (.not. present(tau) .and. associated(local_tau)) &
        deallocate(local_tau, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geqp3', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geqp3:f77_geqp3]].
!> See also: [[mfi_geqp3]], [[f77_geqp3]].
!> Computes a QR factorization with column pivoting:
!> \( A P = Q R \). `jpvt` holds the pivot indices (on entry a nonzero
!> entry pins that column; zero lets LAPACK choose) and `tau` the
!> Householder scalars. Both are optional: `jpvt` is allocated and zeroed
!> when absent, `tau` is allocated internally when absent. On exit `jpvt`
!> contains the permutation such that \( A P = Q R \).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_zgeqp3(a, jpvt, tau, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    integer, intent(inout), optional, target :: jpvt(:)
    complex(REAL64), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    integer, pointer :: local_jpvt(:)
    complex(REAL64), pointer :: local_tau(:), work(:)
    real(REAL64), pointer :: rwork(:)
    complex(REAL64) :: s_work(1)
    local_jpvt => null()
    local_tau => null()
    work => null()
    rwork => null()
    m = size(a,1)
    n = size(a,2)
    lda = max(1,size(a,1))
    local_info = 0
    allocation_status = 0
    if (present(jpvt)) then
        if (size(jpvt) < n) then
            local_info = -1001
            goto 404
        end if
        local_jpvt => jpvt
    else
        allocate(local_jpvt(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        local_jpvt = 0
    end if
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if

    ! Retrieve work array size
    allocate(rwork(max(1,2*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    lwork = -1
    call f77_geqp3(m, n, a, lda, local_jpvt, local_tau, s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_geqp3(m, n, a, lda, local_jpvt, local_tau, work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(jpvt) .and. associated(local_jpvt)) &
        deallocate(local_jpvt, stat=deallocation_status)
    if (.not. present(tau) .and. associated(local_tau)) &
        deallocate(local_tau, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geqp3', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geqr2:f77_geqr2]].
!> See also: [[mfi_geqr2]], [[f77_geqr2]].
pure subroutine mfi_sgeqr2(a, tau, info)
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, allocation_status, deallocation_status
    real(REAL32), pointer :: local_tau(:), work(:)
    local_tau => null()
    work => null()
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    local_info = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    allocate(work(max(1, n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_geqr2(m,n,a,lda,local_tau,work,local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
 404 continue
    if (.not. present(tau) .and. associated(local_tau)) &
        deallocate(local_tau, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geqr2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geqr2:f77_geqr2]].
!> See also: [[mfi_geqr2]], [[f77_geqr2]].
pure subroutine mfi_dgeqr2(a, tau, info)
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, allocation_status, deallocation_status
    real(REAL64), pointer :: local_tau(:), work(:)
    local_tau => null()
    work => null()
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    local_info = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    allocate(work(max(1, n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_geqr2(m,n,a,lda,local_tau,work,local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
 404 continue
    if (.not. present(tau) .and. associated(local_tau)) &
        deallocate(local_tau, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geqr2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geqr2:f77_geqr2]].
!> See also: [[mfi_geqr2]], [[f77_geqr2]].
pure subroutine mfi_cgeqr2(a, tau, info)
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, allocation_status, deallocation_status
    complex(REAL32), pointer :: local_tau(:), work(:)
    local_tau => null()
    work => null()
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    local_info = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    allocate(work(max(1, n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_geqr2(m,n,a,lda,local_tau,work,local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
 404 continue
    if (.not. present(tau) .and. associated(local_tau)) &
        deallocate(local_tau, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geqr2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geqr2:f77_geqr2]].
!> See also: [[mfi_geqr2]], [[f77_geqr2]].
pure subroutine mfi_zgeqr2(a, tau, info)
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, allocation_status, deallocation_status
    complex(REAL64), pointer :: local_tau(:), work(:)
    local_tau => null()
    work => null()
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    local_info = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    allocate(work(max(1, n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_geqr2(m,n,a,lda,local_tau,work,local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
 404 continue
    if (.not. present(tau) .and. associated(local_tau)) &
        deallocate(local_tau, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geqr2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_lartg:f77_lartg]].
!> See also: [[mfi_lartg]], [[f77_lartg]].
!> Generates a plane rotation so that
!> \( \begin{pmatrix} c & s \\ -\bar{s} & c \end{pmatrix}
!>    \begin{pmatrix} f \\ g \end{pmatrix} =
!>    \begin{pmatrix} r \\ 0 \end{pmatrix} \).
pure subroutine mfi_slartg(f, g, c, s, r)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: f
    real(REAL32), intent(in) :: g
    real(REAL32), intent(out) :: c
    real(REAL32), intent(out) :: s
    real(REAL32), intent(out) :: r
    real(REAL32) :: local_f, local_g
    local_f = f
    local_g = g
    call f77_lartg(local_f, local_g, c, s, r)
end subroutine
!> Modern interface for [[f77_lartg:f77_lartg]].
!> See also: [[mfi_lartg]], [[f77_lartg]].
!> Generates a plane rotation so that
!> \( \begin{pmatrix} c & s \\ -\bar{s} & c \end{pmatrix}
!>    \begin{pmatrix} f \\ g \end{pmatrix} =
!>    \begin{pmatrix} r \\ 0 \end{pmatrix} \).
pure subroutine mfi_dlartg(f, g, c, s, r)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: f
    real(REAL64), intent(in) :: g
    real(REAL64), intent(out) :: c
    real(REAL64), intent(out) :: s
    real(REAL64), intent(out) :: r
    real(REAL64) :: local_f, local_g
    local_f = f
    local_g = g
    call f77_lartg(local_f, local_g, c, s, r)
end subroutine
!> Modern interface for [[f77_lartg:f77_lartg]].
!> See also: [[mfi_lartg]], [[f77_lartg]].
!> Generates a plane rotation so that
!> \( \begin{pmatrix} c & s \\ -\bar{s} & c \end{pmatrix}
!>    \begin{pmatrix} f \\ g \end{pmatrix} =
!>    \begin{pmatrix} r \\ 0 \end{pmatrix} \).
pure subroutine mfi_clartg(f, g, c, s, r)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: f
    complex(REAL32), intent(in) :: g
    real(REAL32), intent(out) :: c
    complex(REAL32), intent(out) :: s
    complex(REAL32), intent(out) :: r
    complex(REAL32) :: local_f, local_g
    local_f = f
    local_g = g
    call f77_lartg(local_f, local_g, c, s, r)
end subroutine
!> Modern interface for [[f77_lartg:f77_lartg]].
!> See also: [[mfi_lartg]], [[f77_lartg]].
!> Generates a plane rotation so that
!> \( \begin{pmatrix} c & s \\ -\bar{s} & c \end{pmatrix}
!>    \begin{pmatrix} f \\ g \end{pmatrix} =
!>    \begin{pmatrix} r \\ 0 \end{pmatrix} \).
pure subroutine mfi_zlartg(f, g, c, s, r)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: f
    complex(REAL64), intent(in) :: g
    real(REAL64), intent(out) :: c
    complex(REAL64), intent(out) :: s
    complex(REAL64), intent(out) :: r
    complex(REAL64) :: local_f, local_g
    local_f = f
    local_g = g
    call f77_lartg(local_f, local_g, c, s, r)
end subroutine
!> Modern interface for [[f77_gerq2:f77_gerq2]].
!> See also: [[mfi_gerq2]], [[f77_gerq2]].
pure subroutine mfi_sgerq2(a, tau, info)
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, allocation_status, deallocation_status
    real(REAL32), pointer :: local_tau(:), work(:)
    local_tau => null()
    work => null()
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    local_info = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    allocate(work(max(1, m)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gerq2(m,n,a,lda,local_tau,work,local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
 404 continue
    if (.not. present(tau) .and. associated(local_tau)) &
        deallocate(local_tau, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gerq2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gerq2:f77_gerq2]].
!> See also: [[mfi_gerq2]], [[f77_gerq2]].
pure subroutine mfi_dgerq2(a, tau, info)
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, allocation_status, deallocation_status
    real(REAL64), pointer :: local_tau(:), work(:)
    local_tau => null()
    work => null()
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    local_info = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    allocate(work(max(1, m)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gerq2(m,n,a,lda,local_tau,work,local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
 404 continue
    if (.not. present(tau) .and. associated(local_tau)) &
        deallocate(local_tau, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gerq2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gerq2:f77_gerq2]].
!> See also: [[mfi_gerq2]], [[f77_gerq2]].
pure subroutine mfi_cgerq2(a, tau, info)
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, allocation_status, deallocation_status
    complex(REAL32), pointer :: local_tau(:), work(:)
    local_tau => null()
    work => null()
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    local_info = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    allocate(work(max(1, m)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gerq2(m,n,a,lda,local_tau,work,local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
 404 continue
    if (.not. present(tau) .and. associated(local_tau)) &
        deallocate(local_tau, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gerq2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gerq2:f77_gerq2]].
!> See also: [[mfi_gerq2]], [[f77_gerq2]].
pure subroutine mfi_zgerq2(a, tau, info)
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, allocation_status, deallocation_status
    complex(REAL64), pointer :: local_tau(:), work(:)
    local_tau => null()
    work => null()
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    local_info = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    allocate(work(max(1, m)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gerq2(m,n,a,lda,local_tau,work,local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
 404 continue
    if (.not. present(tau) .and. associated(local_tau)) &
        deallocate(local_tau, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gerq2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gelqf:f77_gelqf]].
!> See also: [[mfi_gelqf]], [[f77_gelqf]].
pure subroutine mfi_sgelqf(a, tau, info)
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    real(REAL32), pointer :: local_tau(:), work(:)
    real(REAL32), target  :: s_work(1)
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_gelqf(m,n,a,lda,local_tau,s_work,lwork,local_info)
    if (local_info /= 0) goto 404

    lwork = int(s_work(1))
    if (allocation_status == 0) then
        allocate(work(lwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_gelqf(m,n,a,lda,local_tau,work,lwork,local_info)
    else
        local_info = -1000
    end if
    deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (.not. present(tau)) then
        deallocate(local_tau, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gelqf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gelqf:f77_gelqf]].
!> See also: [[mfi_gelqf]], [[f77_gelqf]].
pure subroutine mfi_dgelqf(a, tau, info)
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    real(REAL64), pointer :: local_tau(:), work(:)
    real(REAL64), target  :: s_work(1)
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_gelqf(m,n,a,lda,local_tau,s_work,lwork,local_info)
    if (local_info /= 0) goto 404

    lwork = int(s_work(1))
    if (allocation_status == 0) then
        allocate(work(lwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_gelqf(m,n,a,lda,local_tau,work,lwork,local_info)
    else
        local_info = -1000
    end if
    deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (.not. present(tau)) then
        deallocate(local_tau, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gelqf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gelqf:f77_gelqf]].
!> See also: [[mfi_gelqf]], [[f77_gelqf]].
pure subroutine mfi_cgelqf(a, tau, info)
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    complex(REAL32), pointer :: local_tau(:), work(:)
    complex(REAL32), target  :: s_work(1)
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_gelqf(m,n,a,lda,local_tau,s_work,lwork,local_info)
    if (local_info /= 0) goto 404

    lwork = int(s_work(1))
    if (allocation_status == 0) then
        allocate(work(lwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_gelqf(m,n,a,lda,local_tau,work,lwork,local_info)
    else
        local_info = -1000
    end if
    deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (.not. present(tau)) then
        deallocate(local_tau, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gelqf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gelqf:f77_gelqf]].
!> See also: [[mfi_gelqf]], [[f77_gelqf]].
pure subroutine mfi_zgelqf(a, tau, info)
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    complex(REAL64), pointer :: local_tau(:), work(:)
    complex(REAL64), target  :: s_work(1)
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_gelqf(m,n,a,lda,local_tau,s_work,lwork,local_info)
    if (local_info /= 0) goto 404

    lwork = int(s_work(1))
    if (allocation_status == 0) then
        allocate(work(lwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_gelqf(m,n,a,lda,local_tau,work,lwork,local_info)
    else
        local_info = -1000
    end if
    deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (.not. present(tau)) then
        deallocate(local_tau, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gelqf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geqlf:f77_geqlf]].
!> See also: [[mfi_geqlf]], [[f77_geqlf]].
pure subroutine mfi_sgeqlf(a, tau, info)
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    real(REAL32), pointer :: local_tau(:), work(:)
    real(REAL32), target  :: s_work(1)
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_geqlf(m,n,a,lda,local_tau,s_work,lwork,local_info)
    if (local_info /= 0) goto 404

    lwork = int(s_work(1))
    if (allocation_status == 0) then
        allocate(work(lwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_geqlf(m,n,a,lda,local_tau,work,lwork,local_info)
    else
        local_info = -1000
    end if
    deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (.not. present(tau)) then
        deallocate(local_tau, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geqlf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geqlf:f77_geqlf]].
!> See also: [[mfi_geqlf]], [[f77_geqlf]].
pure subroutine mfi_dgeqlf(a, tau, info)
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    real(REAL64), pointer :: local_tau(:), work(:)
    real(REAL64), target  :: s_work(1)
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_geqlf(m,n,a,lda,local_tau,s_work,lwork,local_info)
    if (local_info /= 0) goto 404

    lwork = int(s_work(1))
    if (allocation_status == 0) then
        allocate(work(lwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_geqlf(m,n,a,lda,local_tau,work,lwork,local_info)
    else
        local_info = -1000
    end if
    deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (.not. present(tau)) then
        deallocate(local_tau, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geqlf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geqlf:f77_geqlf]].
!> See also: [[mfi_geqlf]], [[f77_geqlf]].
pure subroutine mfi_cgeqlf(a, tau, info)
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    complex(REAL32), pointer :: local_tau(:), work(:)
    complex(REAL32), target  :: s_work(1)
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_geqlf(m,n,a,lda,local_tau,s_work,lwork,local_info)
    if (local_info /= 0) goto 404

    lwork = int(s_work(1))
    if (allocation_status == 0) then
        allocate(work(lwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_geqlf(m,n,a,lda,local_tau,work,lwork,local_info)
    else
        local_info = -1000
    end if
    deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (.not. present(tau)) then
        deallocate(local_tau, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geqlf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geqlf:f77_geqlf]].
!> See also: [[mfi_geqlf]], [[f77_geqlf]].
pure subroutine mfi_zgeqlf(a, tau, info)
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    complex(REAL64), pointer :: local_tau(:), work(:)
    complex(REAL64), target  :: s_work(1)
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_geqlf(m,n,a,lda,local_tau,s_work,lwork,local_info)
    if (local_info /= 0) goto 404

    lwork = int(s_work(1))
    if (allocation_status == 0) then
        allocate(work(lwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_geqlf(m,n,a,lda,local_tau,work,lwork,local_info)
    else
        local_info = -1000
    end if
    deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (.not. present(tau)) then
        deallocate(local_tau, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geqlf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geqrf:f77_geqrf]].
!> See also: [[mfi_geqrf]], [[f77_geqrf]].
pure subroutine mfi_sgeqrf(a, tau, info)
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    real(REAL32), pointer :: local_tau(:), work(:)
    real(REAL32), target  :: s_work(1)
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_geqrf(m,n,a,lda,local_tau,s_work,lwork,local_info)
    if (local_info /= 0) goto 404

    lwork = int(s_work(1))
    if (allocation_status == 0) then
        allocate(work(lwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_geqrf(m,n,a,lda,local_tau,work,lwork,local_info)
    else
        local_info = -1000
    end if
    deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (.not. present(tau)) then
        deallocate(local_tau, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geqrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geqrf:f77_geqrf]].
!> See also: [[mfi_geqrf]], [[f77_geqrf]].
pure subroutine mfi_dgeqrf(a, tau, info)
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    real(REAL64), pointer :: local_tau(:), work(:)
    real(REAL64), target  :: s_work(1)
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_geqrf(m,n,a,lda,local_tau,s_work,lwork,local_info)
    if (local_info /= 0) goto 404

    lwork = int(s_work(1))
    if (allocation_status == 0) then
        allocate(work(lwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_geqrf(m,n,a,lda,local_tau,work,lwork,local_info)
    else
        local_info = -1000
    end if
    deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (.not. present(tau)) then
        deallocate(local_tau, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geqrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geqrf:f77_geqrf]].
!> See also: [[mfi_geqrf]], [[f77_geqrf]].
pure subroutine mfi_cgeqrf(a, tau, info)
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    complex(REAL32), pointer :: local_tau(:), work(:)
    complex(REAL32), target  :: s_work(1)
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_geqrf(m,n,a,lda,local_tau,s_work,lwork,local_info)
    if (local_info /= 0) goto 404

    lwork = int(s_work(1))
    if (allocation_status == 0) then
        allocate(work(lwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_geqrf(m,n,a,lda,local_tau,work,lwork,local_info)
    else
        local_info = -1000
    end if
    deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (.not. present(tau)) then
        deallocate(local_tau, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geqrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geqrf:f77_geqrf]].
!> See also: [[mfi_geqrf]], [[f77_geqrf]].
pure subroutine mfi_zgeqrf(a, tau, info)
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    complex(REAL64), pointer :: local_tau(:), work(:)
    complex(REAL64), target  :: s_work(1)
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_geqrf(m,n,a,lda,local_tau,s_work,lwork,local_info)
    if (local_info /= 0) goto 404

    lwork = int(s_work(1))
    if (allocation_status == 0) then
        allocate(work(lwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_geqrf(m,n,a,lda,local_tau,work,lwork,local_info)
    else
        local_info = -1000
    end if
    deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (.not. present(tau)) then
        deallocate(local_tau, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geqrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gerqf:f77_gerqf]].
!> See also: [[mfi_gerqf]], [[f77_gerqf]].
pure subroutine mfi_sgerqf(a, tau, info)
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    real(REAL32), pointer :: local_tau(:), work(:)
    real(REAL32), target  :: s_work(1)
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_gerqf(m,n,a,lda,local_tau,s_work,lwork,local_info)
    if (local_info /= 0) goto 404

    lwork = int(s_work(1))
    if (allocation_status == 0) then
        allocate(work(lwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_gerqf(m,n,a,lda,local_tau,work,lwork,local_info)
    else
        local_info = -1000
    end if
    deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (.not. present(tau)) then
        deallocate(local_tau, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gerqf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gerqf:f77_gerqf]].
!> See also: [[mfi_gerqf]], [[f77_gerqf]].
pure subroutine mfi_dgerqf(a, tau, info)
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    real(REAL64), pointer :: local_tau(:), work(:)
    real(REAL64), target  :: s_work(1)
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_gerqf(m,n,a,lda,local_tau,s_work,lwork,local_info)
    if (local_info /= 0) goto 404

    lwork = int(s_work(1))
    if (allocation_status == 0) then
        allocate(work(lwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_gerqf(m,n,a,lda,local_tau,work,lwork,local_info)
    else
        local_info = -1000
    end if
    deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (.not. present(tau)) then
        deallocate(local_tau, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gerqf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gerqf:f77_gerqf]].
!> See also: [[mfi_gerqf]], [[f77_gerqf]].
pure subroutine mfi_cgerqf(a, tau, info)
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    complex(REAL32), pointer :: local_tau(:), work(:)
    complex(REAL32), target  :: s_work(1)
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_gerqf(m,n,a,lda,local_tau,s_work,lwork,local_info)
    if (local_info /= 0) goto 404

    lwork = int(s_work(1))
    if (allocation_status == 0) then
        allocate(work(lwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_gerqf(m,n,a,lda,local_tau,work,lwork,local_info)
    else
        local_info = -1000
    end if
    deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (.not. present(tau)) then
        deallocate(local_tau, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gerqf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gerqf:f77_gerqf]].
!> See also: [[mfi_gerqf]], [[f77_gerqf]].
pure subroutine mfi_zgerqf(a, tau, info)
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(out), optional, target :: tau(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    complex(REAL64), pointer :: local_tau(:), work(:)
    complex(REAL64), target  :: s_work(1)
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    if (present(tau)) then
        if (size(tau) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_tau => tau
    else
        allocate(local_tau(min(m,n)), stat=allocation_status)
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_gerqf(m,n,a,lda,local_tau,s_work,lwork,local_info)
    if (local_info /= 0) goto 404

    lwork = int(s_work(1))
    if (allocation_status == 0) then
        allocate(work(lwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_gerqf(m,n,a,lda,local_tau,work,lwork,local_info)
    else
        local_info = -1000
    end if
    deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (.not. present(tau)) then
        deallocate(local_tau, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gerqf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_getrf:f77_getrf]].
!> See also: [[mfi_getrf]], [[f77_getrf]].
pure subroutine mfi_sgetrf(a, ipiv, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    if (present(ipiv)) then
        local_ipiv => ipiv
    else
        allocate(local_ipiv(min(m,n)), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_getrf(m,n,a,lda,local_ipiv,local_info)
    else
        local_info = -1000
    end if
    if (.not. present(ipiv)) then
        deallocate(local_ipiv, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_getrf:f77_getrf]].
!> See also: [[mfi_getrf]], [[f77_getrf]].
pure subroutine mfi_dgetrf(a, ipiv, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    if (present(ipiv)) then
        local_ipiv => ipiv
    else
        allocate(local_ipiv(min(m,n)), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_getrf(m,n,a,lda,local_ipiv,local_info)
    else
        local_info = -1000
    end if
    if (.not. present(ipiv)) then
        deallocate(local_ipiv, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_getrf:f77_getrf]].
!> See also: [[mfi_getrf]], [[f77_getrf]].
pure subroutine mfi_cgetrf(a, ipiv, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    if (present(ipiv)) then
        local_ipiv => ipiv
    else
        allocate(local_ipiv(min(m,n)), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_getrf(m,n,a,lda,local_ipiv,local_info)
    else
        local_info = -1000
    end if
    if (.not. present(ipiv)) then
        deallocate(local_ipiv, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_getrf:f77_getrf]].
!> See also: [[mfi_getrf]], [[f77_getrf]].
pure subroutine mfi_zgetrf(a, ipiv, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    if (present(ipiv)) then
        local_ipiv => ipiv
    else
        allocate(local_ipiv(min(m,n)), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_getrf(m,n,a,lda,local_ipiv,local_info)
    else
        local_info = -1000
    end if
    if (.not. present(ipiv)) then
        deallocate(local_ipiv, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_getf2:f77_getf2]].
!> See also: [[mfi_getf2]], [[f77_getf2]].
pure subroutine mfi_sgetf2(a, ipiv, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    if (present(ipiv)) then
        local_ipiv => ipiv
    else
        allocate(local_ipiv(min(m,n)), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_getf2(m,n,a,lda,local_ipiv,local_info)
    else
        local_info = -1000
    end if
    if (.not. present(ipiv)) then
        deallocate(local_ipiv, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getf2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_getf2:f77_getf2]].
!> See also: [[mfi_getf2]], [[f77_getf2]].
pure subroutine mfi_dgetf2(a, ipiv, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    if (present(ipiv)) then
        local_ipiv => ipiv
    else
        allocate(local_ipiv(min(m,n)), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_getf2(m,n,a,lda,local_ipiv,local_info)
    else
        local_info = -1000
    end if
    if (.not. present(ipiv)) then
        deallocate(local_ipiv, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getf2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_getf2:f77_getf2]].
!> See also: [[mfi_getf2]], [[f77_getf2]].
pure subroutine mfi_cgetf2(a, ipiv, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    if (present(ipiv)) then
        local_ipiv => ipiv
    else
        allocate(local_ipiv(min(m,n)), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_getf2(m,n,a,lda,local_ipiv,local_info)
    else
        local_info = -1000
    end if
    if (.not. present(ipiv)) then
        deallocate(local_ipiv, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getf2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_getf2:f77_getf2]].
!> See also: [[mfi_getf2]], [[f77_getf2]].
pure subroutine mfi_zgetf2(a, ipiv, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    allocation_status = 0
    if (present(ipiv)) then
        local_ipiv => ipiv
    else
        allocate(local_ipiv(min(m,n)), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_getf2(m,n,a,lda,local_ipiv,local_info)
    else
        local_info = -1000
    end if
    if (.not. present(ipiv)) then
        deallocate(local_ipiv, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getf2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_getri:f77_getri]].
!> See also: [[mfi_getri]], [[f77_getri]].
pure subroutine mfi_sgetri(a, ipiv, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    integer, intent(in) :: ipiv(:)
    real(REAL32), pointer :: work(:)
    real(REAL32) :: s_work(1)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    lda = max(1,size(a,1))
    n = size(a,2)
    lwork = -1
    call f77_getri(n,a,lda,ipiv,s_work,lwork,local_info)
    if (local_info /= 0) goto 404
    lwork = int(s_work(1))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_getri(n,a,lda,ipiv,work,lwork,local_info)
    else
        local_info = -1000
    end if
    deallocate(work, stat=deallocation_status)
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_getri:f77_getri]].
!> See also: [[mfi_getri]], [[f77_getri]].
pure subroutine mfi_dgetri(a, ipiv, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    integer, intent(in) :: ipiv(:)
    real(REAL64), pointer :: work(:)
    real(REAL64) :: s_work(1)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    lda = max(1,size(a,1))
    n = size(a,2)
    lwork = -1
    call f77_getri(n,a,lda,ipiv,s_work,lwork,local_info)
    if (local_info /= 0) goto 404
    lwork = int(s_work(1))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_getri(n,a,lda,ipiv,work,lwork,local_info)
    else
        local_info = -1000
    end if
    deallocate(work, stat=deallocation_status)
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_getri:f77_getri]].
!> See also: [[mfi_getri]], [[f77_getri]].
pure subroutine mfi_cgetri(a, ipiv, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    integer, intent(in) :: ipiv(:)
    complex(REAL32), pointer :: work(:)
    complex(REAL32) :: s_work(1)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    lda = max(1,size(a,1))
    n = size(a,2)
    lwork = -1
    call f77_getri(n,a,lda,ipiv,s_work,lwork,local_info)
    if (local_info /= 0) goto 404
    lwork = int(s_work(1))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_getri(n,a,lda,ipiv,work,lwork,local_info)
    else
        local_info = -1000
    end if
    deallocate(work, stat=deallocation_status)
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_getri:f77_getri]].
!> See also: [[mfi_getri]], [[f77_getri]].
pure subroutine mfi_zgetri(a, ipiv, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    integer, intent(in) :: ipiv(:)
    complex(REAL64), pointer :: work(:)
    complex(REAL64) :: s_work(1)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    lda = max(1,size(a,1))
    n = size(a,2)
    lwork = -1
    call f77_getri(n,a,lda,ipiv,s_work,lwork,local_info)
    if (local_info /= 0) goto 404
    lwork = int(s_work(1))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_getri(n,a,lda,ipiv,work,lwork,local_info)
    else
        local_info = -1000
    end if
    deallocate(work, stat=deallocation_status)
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_getrs:f77_getrs]].
!> See also: [[mfi_getrs]], [[f77_getrs]].
pure subroutine mfi_sgetrs(a,ipiv,b,trans,info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    integer, intent(in) :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character, intent(in), optional :: trans
    character :: local_trans
    integer :: n, nrhs, lda, ldb
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    call f77_getrs(local_trans,n,nrhs,a,lda,ipiv,b,ldb,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_getrs:f77_getrs]].
!> See also: [[mfi_getrs]], [[f77_getrs]].
pure subroutine mfi_dgetrs(a,ipiv,b,trans,info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    integer, intent(in) :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character, intent(in), optional :: trans
    character :: local_trans
    integer :: n, nrhs, lda, ldb
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    call f77_getrs(local_trans,n,nrhs,a,lda,ipiv,b,ldb,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_getrs:f77_getrs]].
!> See also: [[mfi_getrs]], [[f77_getrs]].
pure subroutine mfi_cgetrs(a,ipiv,b,trans,info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    integer, intent(in) :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character, intent(in), optional :: trans
    character :: local_trans
    integer :: n, nrhs, lda, ldb
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    call f77_getrs(local_trans,n,nrhs,a,lda,ipiv,b,ldb,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_getrs:f77_getrs]].
!> See also: [[mfi_getrs]], [[f77_getrs]].
pure subroutine mfi_zgetrs(a,ipiv,b,trans,info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    integer, intent(in) :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character, intent(in), optional :: trans
    character :: local_trans
    integer :: n, nrhs, lda, ldb
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    call f77_getrs(local_trans,n,nrhs,a,lda,ipiv,b,ldb,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hetrf:f77_hetrf]].
!> See also: [[mfi_hetrf]], [[f77_hetrf]].
!> Computes the factorization of a Hermitian matrix using the Bunch-Kaufman diagonal pivoting method
!>
!> The factorization has the form:
!> - A = U*D*U**H (if uplo='U') or
!> - A = L*D*L**H (if uplo='L')
!>
!> where U (or L) is a product of permutation and unit upper (lower) triangular matrices,
!> and D is block diagonal with 1-by-1 and 2-by-2 diagonal blocks.
!>
!> Parameters:
!> - `a` (inout): On entry, the Hermitian matrix A. On exit, the block diagonal matrix D
!>                and the multipliers used to obtain the factor U or L.
!> - `uplo` (in, optional): Specifies whether the upper ('U') or lower ('L') triangular part
!>                of the Hermitian matrix A is stored. Default: 'U'
!> - `ipiv` (out, optional): The pivot indices that define the permutation matrix P.
!>                If ipiv is not provided, it will be allocated internally.
!> - `info` (out, optional): Output status: 0 for success, < 0 for illegal argument,
!>                > 0 if D(k,k) is exactly zero.
pure subroutine mfi_chetrf(a, uplo, ipiv, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    complex(REAL32) :: s_work(1)  ! Work array for workspace query
    integer, pointer :: local_ipiv(:)
    complex(REAL32), pointer :: work(:)
    local_ipiv => null()
    work => null()
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    allocation_status = 0

    if (present(ipiv)) then
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_hetrf(local_uplo, n, a, lda, local_ipiv, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    if (allocation_status == 0) then
        allocate(work(lwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_hetrf(local_uplo, n, a, lda, local_ipiv, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (.not. present(ipiv)) then
        if (associated(local_ipiv)) deallocate(local_ipiv, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hetrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hetrf:f77_hetrf]].
!> See also: [[mfi_hetrf]], [[f77_hetrf]].
!> Computes the factorization of a Hermitian matrix using the Bunch-Kaufman diagonal pivoting method
!>
!> The factorization has the form:
!> - A = U*D*U**H (if uplo='U') or
!> - A = L*D*L**H (if uplo='L')
!>
!> where U (or L) is a product of permutation and unit upper (lower) triangular matrices,
!> and D is block diagonal with 1-by-1 and 2-by-2 diagonal blocks.
!>
!> Parameters:
!> - `a` (inout): On entry, the Hermitian matrix A. On exit, the block diagonal matrix D
!>                and the multipliers used to obtain the factor U or L.
!> - `uplo` (in, optional): Specifies whether the upper ('U') or lower ('L') triangular part
!>                of the Hermitian matrix A is stored. Default: 'U'
!> - `ipiv` (out, optional): The pivot indices that define the permutation matrix P.
!>                If ipiv is not provided, it will be allocated internally.
!> - `info` (out, optional): Output status: 0 for success, < 0 for illegal argument,
!>                > 0 if D(k,k) is exactly zero.
pure subroutine mfi_zhetrf(a, uplo, ipiv, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    complex(REAL64) :: s_work(1)  ! Work array for workspace query
    integer, pointer :: local_ipiv(:)
    complex(REAL64), pointer :: work(:)
    local_ipiv => null()
    work => null()
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    allocation_status = 0

    if (present(ipiv)) then
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_hetrf(local_uplo, n, a, lda, local_ipiv, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    if (allocation_status == 0) then
        allocate(work(lwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_hetrf(local_uplo, n, a, lda, local_ipiv, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (.not. present(ipiv)) then
        if (associated(local_ipiv)) deallocate(local_ipiv, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hetrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hegv:f77_hegv]].
!> See also: [[mfi_hegv]], [[f77_hegv]].
pure subroutine mfi_chegv(a, b, w, itype, jobz, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    real(REAL32), intent(out) :: w(:)
    integer, intent(in), optional :: itype
    integer :: local_itype
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    complex(REAL32),      pointer :: work(:)
    real(REAL32), pointer :: rwork(:)
    complex(REAL32) :: s_work(1)
    integer :: n, lda, ldb, lwork, allocation_status, deallocation_status
    if (present(itype)) then
        local_itype = itype
    else
        local_itype = 1
    end if
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    allocation_status = 0
    allocate(rwork(max(1,3*N-2)), stat=allocation_status)
    lwork = -1
    call f77_hegv(local_itype,local_jobz,local_uplo,n,a,lda,b,ldb,w,s_work,lwork,rwork,local_info)
    if (local_info /= 0) goto 404
    lwork = int(s_work(1))
    if (allocation_status == 0) then
        allocate(work(lwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_hegv(local_itype,local_jobz,local_uplo,n,a,lda,b,ldb,w,work,lwork,rwork,local_info)
    else
        local_info = -1000
    end if
    deallocate(work, stat=deallocation_status)
404 continue
    deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hegv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hegv:f77_hegv]].
!> See also: [[mfi_hegv]], [[f77_hegv]].
pure subroutine mfi_zhegv(a, b, w, itype, jobz, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    real(REAL64), intent(out) :: w(:)
    integer, intent(in), optional :: itype
    integer :: local_itype
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    complex(REAL64),      pointer :: work(:)
    real(REAL64), pointer :: rwork(:)
    complex(REAL64) :: s_work(1)
    integer :: n, lda, ldb, lwork, allocation_status, deallocation_status
    if (present(itype)) then
        local_itype = itype
    else
        local_itype = 1
    end if
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    allocation_status = 0
    allocate(rwork(max(1,3*N-2)), stat=allocation_status)
    lwork = -1
    call f77_hegv(local_itype,local_jobz,local_uplo,n,a,lda,b,ldb,w,s_work,lwork,rwork,local_info)
    if (local_info /= 0) goto 404
    lwork = int(s_work(1))
    if (allocation_status == 0) then
        allocate(work(lwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_hegv(local_itype,local_jobz,local_uplo,n,a,lda,b,ldb,w,work,lwork,rwork,local_info)
    else
        local_info = -1000
    end if
    deallocate(work, stat=deallocation_status)
404 continue
    deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hegv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_heevd:f77_heevd]].
!> See also: [[mfi_heevd]], [[f77_heevd]].
pure subroutine mfi_cheevd(a, w, jobz, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out) :: w(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    complex(REAL32),      pointer :: work(:)
    real(REAL32), pointer :: rwork(:)
    integer,       pointer :: iwork(:)
    complex(REAL32)      :: s_work(1)
    real(REAL32) :: s_rwork(1)
    integer       :: s_iwork(1)
    integer :: n, lda, lwork, lrwork, liwork, allocation_status, deallocation_status
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n   = size(a,2)
    allocation_status = 0
    lwork  = -1
    lrwork = -1
    liwork = -1

    call f77_heevd(local_jobz,local_uplo,n,a,lda,w, &
                      s_work,lwork,s_rwork,lrwork,s_iwork,liwork,local_info)
    if (local_info /= 0) goto 404
    lwork  = int(s_work(1))
    lrwork = int(s_rwork(1))
    liwork = int(s_iwork(1))

    allocate(iwork(liwork), stat=allocation_status)

    if (allocation_status == 0) then
        allocate(rwork(lrwork), stat=allocation_status)
        allocate(work(lwork),   stat=allocation_status)
        call f77_heevd(local_jobz,local_uplo,n,a,lda,w, &
                      work,lwork,rwork,lrwork,iwork,liwork,local_info)
    else
        local_info = -1000
    end if
    deallocate(iwork, stat=deallocation_status)
    deallocate(rwork, stat=deallocation_status)
    deallocate(work,  stat=deallocation_status)
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_heevd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_heevd:f77_heevd]].
!> See also: [[mfi_heevd]], [[f77_heevd]].
pure subroutine mfi_zheevd(a, w, jobz, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out) :: w(:)
    integer, intent(out), optional :: info
    integer :: local_info
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    complex(REAL64),      pointer :: work(:)
    real(REAL64), pointer :: rwork(:)
    integer,       pointer :: iwork(:)
    complex(REAL64)      :: s_work(1)
    real(REAL64) :: s_rwork(1)
    integer       :: s_iwork(1)
    integer :: n, lda, lwork, lrwork, liwork, allocation_status, deallocation_status
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n   = size(a,2)
    allocation_status = 0
    lwork  = -1
    lrwork = -1
    liwork = -1

    call f77_heevd(local_jobz,local_uplo,n,a,lda,w, &
                      s_work,lwork,s_rwork,lrwork,s_iwork,liwork,local_info)
    if (local_info /= 0) goto 404
    lwork  = int(s_work(1))
    lrwork = int(s_rwork(1))
    liwork = int(s_iwork(1))

    allocate(iwork(liwork), stat=allocation_status)

    if (allocation_status == 0) then
        allocate(rwork(lrwork), stat=allocation_status)
        allocate(work(lwork),   stat=allocation_status)
        call f77_heevd(local_jobz,local_uplo,n,a,lda,w, &
                      work,lwork,rwork,lrwork,iwork,liwork,local_info)
    else
        local_info = -1000
    end if
    deallocate(iwork, stat=deallocation_status)
    deallocate(rwork, stat=deallocation_status)
    deallocate(work,  stat=deallocation_status)
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_heevd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_heevr:f77_heevr]].
!> See also: [[mfi_heevr]], [[f77_heevr]].
!> Computes selected eigenvalues and, optionally, eigenvectors of a Hermitian matrix using RRR
pure subroutine mfi_cheevr(a, w, jobz, uplo, range, vl, vu, il, iu, abstol, m, z, isuppz, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out) :: w(:)
    complex(REAL32),      intent(out), optional, target :: z(:,:)
    integer,           intent(out), optional, target :: isuppz(:)
    integer,           intent(out), optional :: m
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: range
    character :: local_range
    real(REAL32), intent(in), optional :: vl
    real(REAL32) :: local_vl
    real(REAL32), intent(in), optional :: vu
    real(REAL32) :: local_vu
    real(REAL32), intent(in), optional :: abstol
    real(REAL32) :: local_abstol
    integer, intent(in), optional :: il
    integer :: local_il
    integer, intent(in), optional :: iu
    integer :: local_iu
    integer, intent(out), optional :: info
    integer :: local_info
    complex(REAL32),      pointer :: work(:), local_z(:,:)
    real(REAL32),      pointer :: rwork(:)
    integer,           pointer :: iwork(:), local_isuppz(:)
    complex(REAL32)      :: s_work(1)
    real(REAL32) :: s_rwork(1)
    integer       :: s_iwork(1)
    integer :: n, lda, ldz, lwork, lrwork, liwork, allocation_status, deallocation_status
    integer :: local_m
    complex(REAL32), target :: l_z(1,1)
    integer, target :: l_isuppz(2*size(a,1))  ! Default size for isuppz when not present
    work => null()
    rwork => null()
    iwork => null()
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(range)) then
        local_range = range
    else
        local_range = 'A'
    end if
    if (present(vl)) then
        local_vl = vl
    else
        local_vl = 0.0_wp
    end if
    if (present(vu)) then
        local_vu = vu
    else
        local_vu = 0.0_wp
    end if
    if (present(il)) then
        local_il = il
    else
        local_il = 1
    end if
    if (present(iu)) then
        local_iu = iu
    else
        local_iu = size(a,1)
    end if
    if (present(abstol)) then
        local_abstol = abstol
    else
        local_abstol = 0.0_wp
    end if
    lda = max(1,size(a,1))
    n   = size(a,2)
    if (present(z)) then
        ldz = max(1,size(z,1))
    else
        ldz = 1
    end if
    allocation_status = 0
    lwork  = -1
    lrwork = -1
    liwork = -1
    
    ! Set up pointers
    if (present(z)) then
        local_z => z
    else
        local_z => l_z
    end if
    
    if (present(isuppz)) then
        local_isuppz => isuppz
    else
        local_isuppz => l_isuppz
    end if

    ! Query workspace size
    call f77_heevr(local_jobz, local_range, local_uplo, n, a, lda, &
                      local_vl, local_vu, local_il, local_iu, local_abstol, &
                      local_m, w, local_z, ldz, local_isuppz, s_work, lwork, s_rwork, lrwork, &
                      s_iwork, liwork, local_info)
    if (local_info /= 0) goto 404
    
    lwork  = max(1, int(real(s_work(1), wp)))
    lrwork = max(1, int(s_rwork(1)))
    liwork = max(1, int(s_iwork(1)))

    allocate(iwork(liwork), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(rwork(lrwork), stat=allocation_status)
        if (allocation_status == 0) then
            allocate(work(lwork), stat=allocation_status)
            if (allocation_status == 0) then
                ! Call the actual routine
                call f77_heevr(local_jobz, local_range, local_uplo, n, a, lda, &
                              local_vl, local_vu, local_il, local_iu, local_abstol, &
                              local_m, w, local_z, ldz, local_isuppz, work, lwork, rwork, lrwork, &
                              iwork, liwork, local_info)

                ! Copy results if needed
                if (present(m)) m = local_m
            else
                local_info = -1000
            end if
        else
            local_info = -1000
        end if
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_heevr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_heevr:f77_heevr]].
!> See also: [[mfi_heevr]], [[f77_heevr]].
!> Computes selected eigenvalues and, optionally, eigenvectors of a Hermitian matrix using RRR
pure subroutine mfi_zheevr(a, w, jobz, uplo, range, vl, vu, il, iu, abstol, m, z, isuppz, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out) :: w(:)
    complex(REAL64),      intent(out), optional, target :: z(:,:)
    integer,           intent(out), optional, target :: isuppz(:)
    integer,           intent(out), optional :: m
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: range
    character :: local_range
    real(REAL64), intent(in), optional :: vl
    real(REAL64) :: local_vl
    real(REAL64), intent(in), optional :: vu
    real(REAL64) :: local_vu
    real(REAL64), intent(in), optional :: abstol
    real(REAL64) :: local_abstol
    integer, intent(in), optional :: il
    integer :: local_il
    integer, intent(in), optional :: iu
    integer :: local_iu
    integer, intent(out), optional :: info
    integer :: local_info
    complex(REAL64),      pointer :: work(:), local_z(:,:)
    real(REAL64),      pointer :: rwork(:)
    integer,           pointer :: iwork(:), local_isuppz(:)
    complex(REAL64)      :: s_work(1)
    real(REAL64) :: s_rwork(1)
    integer       :: s_iwork(1)
    integer :: n, lda, ldz, lwork, lrwork, liwork, allocation_status, deallocation_status
    integer :: local_m
    complex(REAL64), target :: l_z(1,1)
    integer, target :: l_isuppz(2*size(a,1))  ! Default size for isuppz when not present
    work => null()
    rwork => null()
    iwork => null()
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(range)) then
        local_range = range
    else
        local_range = 'A'
    end if
    if (present(vl)) then
        local_vl = vl
    else
        local_vl = 0.0_wp
    end if
    if (present(vu)) then
        local_vu = vu
    else
        local_vu = 0.0_wp
    end if
    if (present(il)) then
        local_il = il
    else
        local_il = 1
    end if
    if (present(iu)) then
        local_iu = iu
    else
        local_iu = size(a,1)
    end if
    if (present(abstol)) then
        local_abstol = abstol
    else
        local_abstol = 0.0_wp
    end if
    lda = max(1,size(a,1))
    n   = size(a,2)
    if (present(z)) then
        ldz = max(1,size(z,1))
    else
        ldz = 1
    end if
    allocation_status = 0
    lwork  = -1
    lrwork = -1
    liwork = -1
    
    ! Set up pointers
    if (present(z)) then
        local_z => z
    else
        local_z => l_z
    end if
    
    if (present(isuppz)) then
        local_isuppz => isuppz
    else
        local_isuppz => l_isuppz
    end if

    ! Query workspace size
    call f77_heevr(local_jobz, local_range, local_uplo, n, a, lda, &
                      local_vl, local_vu, local_il, local_iu, local_abstol, &
                      local_m, w, local_z, ldz, local_isuppz, s_work, lwork, s_rwork, lrwork, &
                      s_iwork, liwork, local_info)
    if (local_info /= 0) goto 404
    
    lwork  = max(1, int(real(s_work(1), wp)))
    lrwork = max(1, int(s_rwork(1)))
    liwork = max(1, int(s_iwork(1)))

    allocate(iwork(liwork), stat=allocation_status)
    if (allocation_status == 0) then
        allocate(rwork(lrwork), stat=allocation_status)
        if (allocation_status == 0) then
            allocate(work(lwork), stat=allocation_status)
            if (allocation_status == 0) then
                ! Call the actual routine
                call f77_heevr(local_jobz, local_range, local_uplo, n, a, lda, &
                              local_vl, local_vu, local_il, local_iu, local_abstol, &
                              local_m, w, local_z, ldz, local_isuppz, work, lwork, rwork, lrwork, &
                              iwork, liwork, local_info)

                ! Copy results if needed
                if (present(m)) m = local_m
            else
                local_info = -1000
            end if
        else
            local_info = -1000
        end if
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_heevr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_heevx:f77_heevx]].
!> See also: [[mfi_heevx]], [[f77_heevx]].
!> Computes selected eigenvalues and, optionally, eigenvectors
!> of a complex Hermitian matrix.
pure subroutine mfi_cheevx(a, w, uplo, z, vl, vu, il, iu, m, ifail, abstol, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out) :: w(:)
    character(len=1), intent(in), optional :: uplo
    complex(REAL32),      intent(out), optional :: z(:,:)
    real(REAL32),      intent(in), optional :: vl, vu, abstol
    integer,          intent(in), optional :: il, iu
    integer,          intent(out), optional :: m, info
    integer, intent(out), optional, target :: ifail(:)
    complex(REAL32),      pointer :: work(:)
    real(REAL32), pointer :: rwork(:)
    integer,       pointer :: iwork(:), local_ifail(:)
    complex(REAL32)      :: s_work(1)
    real(REAL32) :: s_rwork(1)
    integer       :: s_iwork(1)
    integer :: n, lda, ldz, lwork, allocation_status, deallocation_status
    logical :: owned_ifail
    character(1) :: jobz, range
    character(len=1) :: local_uplo
    real(REAL32) :: local_vl, local_vu, local_abstol
    integer :: local_il, local_iu
    integer :: local_m, local_info
    work => null()
    rwork => null()
    iwork => null()
    local_ifail => null()
    owned_ifail = .false.
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    n = size(a, 1)
    lda = max(1, n)
    if (present(z)) then
        jobz = 'V'
        ldz = max(1, size(z, 1))
    else
        jobz = 'N'
        ldz = 1
    end if
    IF((PRESENT(vl).OR.PRESENT(vu)).AND.(PRESENT(il).OR.PRESENT(iu))) THEN
        local_info=-1001; GOTO 404
    ELSEIF((PRESENT(vl).OR.PRESENT(vu))) THEN
        range = 'V'
    ELSEIF((PRESENT(il).OR.PRESENT(iu))) THEN
        range = 'I'
    ELSE
        range = 'A'
    ENDIF
    ! Always provide ifail — LAPACK writes n elements to it
    IF(PRESENT(ifail)) THEN
        local_ifail => ifail
    ELSE
        allocate(local_ifail(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        owned_ifail = .true.
    ENDIF
    if (present(il)) then; local_il = il; else; local_il = 1; end if
    if (present(iu)) then; local_iu = iu; else; local_iu = n; end if
    if (present(vl)) then; local_vl = vl; else; local_vl = -huge(0.0_wp); end if
    if (present(vu)) then; local_vu = vu; else; local_vu = huge(0.0_wp); end if
    if (present(abstol)) then; local_abstol = abstol; else; local_abstol = 0.0_wp; end if
    allocation_status = 0
    lwork = -1
    if (present(z)) then
        call f77_heevx(jobz, range, local_uplo, n, a, lda, local_vl, local_vu, &
                          local_il, local_iu, local_abstol, local_m, w, z, ldz, &
                          s_work, lwork, s_rwork, s_iwork, local_ifail, local_info)
    else
        call f77_heevx(jobz, range, local_uplo, n, a, lda, local_vl, local_vu, &
                          local_il, local_iu, local_abstol, local_m, w, a, ldz, &
                          s_work, lwork, s_rwork, s_iwork, local_ifail, local_info)
    end if
    if (local_info /= 0) goto 404
    lwork  = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(rwork(7*n), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(iwork(5*n), stat=allocation_status)
    if (allocation_status == 0) then
        if (present(z)) then
            call f77_heevx(jobz, range, local_uplo, n, a, lda, local_vl, local_vu, &
                              local_il, local_iu, local_abstol, local_m, w, z, ldz, &
                              work, lwork, rwork, iwork, local_ifail, local_info)
        else
            call f77_heevx(jobz, range, local_uplo, n, a, lda, local_vl, local_vu, &
                              local_il, local_iu, local_abstol, local_m, w, a, ldz, &
                              work, lwork, rwork, iwork, local_ifail, local_info)
        end if
    else
        local_info = -1000
    end if
    if (present(m)) m = local_m
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (owned_ifail) deallocate(local_ifail, stat=deallocation_status)
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_heevx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_heevx:f77_heevx]].
!> See also: [[mfi_heevx]], [[f77_heevx]].
!> Computes selected eigenvalues and, optionally, eigenvectors
!> of a complex Hermitian matrix.
pure subroutine mfi_zheevx(a, w, uplo, z, vl, vu, il, iu, m, ifail, abstol, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out) :: w(:)
    character(len=1), intent(in), optional :: uplo
    complex(REAL64),      intent(out), optional :: z(:,:)
    real(REAL64),      intent(in), optional :: vl, vu, abstol
    integer,          intent(in), optional :: il, iu
    integer,          intent(out), optional :: m, info
    integer, intent(out), optional, target :: ifail(:)
    complex(REAL64),      pointer :: work(:)
    real(REAL64), pointer :: rwork(:)
    integer,       pointer :: iwork(:), local_ifail(:)
    complex(REAL64)      :: s_work(1)
    real(REAL64) :: s_rwork(1)
    integer       :: s_iwork(1)
    integer :: n, lda, ldz, lwork, allocation_status, deallocation_status
    logical :: owned_ifail
    character(1) :: jobz, range
    character(len=1) :: local_uplo
    real(REAL64) :: local_vl, local_vu, local_abstol
    integer :: local_il, local_iu
    integer :: local_m, local_info
    work => null()
    rwork => null()
    iwork => null()
    local_ifail => null()
    owned_ifail = .false.
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    n = size(a, 1)
    lda = max(1, n)
    if (present(z)) then
        jobz = 'V'
        ldz = max(1, size(z, 1))
    else
        jobz = 'N'
        ldz = 1
    end if
    IF((PRESENT(vl).OR.PRESENT(vu)).AND.(PRESENT(il).OR.PRESENT(iu))) THEN
        local_info=-1001; GOTO 404
    ELSEIF((PRESENT(vl).OR.PRESENT(vu))) THEN
        range = 'V'
    ELSEIF((PRESENT(il).OR.PRESENT(iu))) THEN
        range = 'I'
    ELSE
        range = 'A'
    ENDIF
    ! Always provide ifail — LAPACK writes n elements to it
    IF(PRESENT(ifail)) THEN
        local_ifail => ifail
    ELSE
        allocate(local_ifail(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        owned_ifail = .true.
    ENDIF
    if (present(il)) then; local_il = il; else; local_il = 1; end if
    if (present(iu)) then; local_iu = iu; else; local_iu = n; end if
    if (present(vl)) then; local_vl = vl; else; local_vl = -huge(0.0_wp); end if
    if (present(vu)) then; local_vu = vu; else; local_vu = huge(0.0_wp); end if
    if (present(abstol)) then; local_abstol = abstol; else; local_abstol = 0.0_wp; end if
    allocation_status = 0
    lwork = -1
    if (present(z)) then
        call f77_heevx(jobz, range, local_uplo, n, a, lda, local_vl, local_vu, &
                          local_il, local_iu, local_abstol, local_m, w, z, ldz, &
                          s_work, lwork, s_rwork, s_iwork, local_ifail, local_info)
    else
        call f77_heevx(jobz, range, local_uplo, n, a, lda, local_vl, local_vu, &
                          local_il, local_iu, local_abstol, local_m, w, a, ldz, &
                          s_work, lwork, s_rwork, s_iwork, local_ifail, local_info)
    end if
    if (local_info /= 0) goto 404
    lwork  = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(rwork(7*n), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(iwork(5*n), stat=allocation_status)
    if (allocation_status == 0) then
        if (present(z)) then
            call f77_heevx(jobz, range, local_uplo, n, a, lda, local_vl, local_vu, &
                              local_il, local_iu, local_abstol, local_m, w, z, ldz, &
                              work, lwork, rwork, iwork, local_ifail, local_info)
        else
            call f77_heevx(jobz, range, local_uplo, n, a, lda, local_vl, local_vu, &
                              local_il, local_iu, local_abstol, local_m, w, a, ldz, &
                              work, lwork, rwork, iwork, local_ifail, local_info)
        end if
    else
        local_info = -1000
    end if
    if (present(m)) m = local_m
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (owned_ifail) deallocate(local_ifail, stat=deallocation_status)
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_heevx', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gels:f77_gels]].
!> See also: [[mfi_gels]], [[f77_gels]].
!> Solves overdetermined or underdetermined linear systems using a QR or
!> LQ factorization: \( A X = B \) (TRANS = 'N'), \( A^T X = B \)
!> (TRANS = 'T', real routines) or \( A^H X = B \) (TRANS = 'C',
!> complex routines).
pure subroutine mfi_sgels(a, b, trans, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    real(REAL32) :: s_work(1)
    work => null()
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_gels(local_trans, m, n, nrhs, a, lda, b, ldb, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gels(local_trans, m, n, nrhs, a, lda, b, ldb, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gels', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gels:f77_gels]].
!> See also: [[mfi_gels]], [[f77_gels]].
!> Solves overdetermined or underdetermined linear systems using a QR or
!> LQ factorization: \( A X = B \) (TRANS = 'N'), \( A^T X = B \)
!> (TRANS = 'T', real routines) or \( A^H X = B \) (TRANS = 'C',
!> complex routines).
pure subroutine mfi_dgels(a, b, trans, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    real(REAL64) :: s_work(1)
    work => null()
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_gels(local_trans, m, n, nrhs, a, lda, b, ldb, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gels(local_trans, m, n, nrhs, a, lda, b, ldb, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gels', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gels:f77_gels]].
!> See also: [[mfi_gels]], [[f77_gels]].
!> Solves overdetermined or underdetermined linear systems using a QR or
!> LQ factorization: \( A X = B \) (TRANS = 'N'), \( A^T X = B \)
!> (TRANS = 'T', real routines) or \( A^H X = B \) (TRANS = 'C',
!> complex routines).
pure subroutine mfi_cgels(a, b, trans, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:)
    complex(REAL32) :: s_work(1)
    work => null()
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_gels(local_trans, m, n, nrhs, a, lda, b, ldb, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gels(local_trans, m, n, nrhs, a, lda, b, ldb, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gels', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gels:f77_gels]].
!> See also: [[mfi_gels]], [[f77_gels]].
!> Solves overdetermined or underdetermined linear systems using a QR or
!> LQ factorization: \( A X = B \) (TRANS = 'N'), \( A^T X = B \)
!> (TRANS = 'T', real routines) or \( A^H X = B \) (TRANS = 'C',
!> complex routines).
pure subroutine mfi_zgels(a, b, trans, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:)
    complex(REAL64) :: s_work(1)
    work => null()
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_gels(local_trans, m, n, nrhs, a, lda, b, ldb, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gels(local_trans, m, n, nrhs, a, lda, b, ldb, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gels', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gelss:f77_gelss]].
!> See also: [[mfi_gelss]], [[f77_gelss]].
!> Computes the minimum-norm solution to a linear least squares problem
!> using the singular value decomposition.
pure subroutine mfi_sgelss(a, b, s, rcond, rank, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    real(REAL32), intent(out), optional, target :: s(:)
    real(REAL32), intent(in), optional :: rcond
    real(REAL32) :: local_rcond
    integer, intent(out), optional :: rank
    integer :: local_rank
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    real(REAL32), pointer :: local_s(:), rwork(:)
    real(REAL32) :: s_work(1)
    work => null()
    rwork => null()
    local_s => null()
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    local_info = 0
    local_rank = 0
    allocation_status = 0
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    if (present(s)) then
        if (size(s) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_s => s
    else
        allocate(local_s(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(rcond)) then
        local_rcond = rcond
    else
        local_rcond = -1.0_wp
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gelss(m, n, nrhs, a, lda, b, ldb, local_s, local_rcond, local_rank, &
                      s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gelss(m, n, nrhs, a, lda, b, ldb, local_s, local_rcond, local_rank, &
                          work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(s) .and. associated(local_s)) &
        deallocate(local_s, stat=deallocation_status)
    if (present(rank)) rank = local_rank
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gelss', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gelss:f77_gelss]].
!> See also: [[mfi_gelss]], [[f77_gelss]].
!> Computes the minimum-norm solution to a linear least squares problem
!> using the singular value decomposition.
pure subroutine mfi_dgelss(a, b, s, rcond, rank, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    real(REAL64), intent(out), optional, target :: s(:)
    real(REAL64), intent(in), optional :: rcond
    real(REAL64) :: local_rcond
    integer, intent(out), optional :: rank
    integer :: local_rank
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    real(REAL64), pointer :: local_s(:), rwork(:)
    real(REAL64) :: s_work(1)
    work => null()
    rwork => null()
    local_s => null()
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    local_info = 0
    local_rank = 0
    allocation_status = 0
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    if (present(s)) then
        if (size(s) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_s => s
    else
        allocate(local_s(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(rcond)) then
        local_rcond = rcond
    else
        local_rcond = -1.0_wp
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gelss(m, n, nrhs, a, lda, b, ldb, local_s, local_rcond, local_rank, &
                      s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gelss(m, n, nrhs, a, lda, b, ldb, local_s, local_rcond, local_rank, &
                          work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(s) .and. associated(local_s)) &
        deallocate(local_s, stat=deallocation_status)
    if (present(rank)) rank = local_rank
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gelss', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gelss:f77_gelss]].
!> See also: [[mfi_gelss]], [[f77_gelss]].
!> Computes the minimum-norm solution to a linear least squares problem
!> using the singular value decomposition.
pure subroutine mfi_cgelss(a, b, s, rcond, rank, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    real(REAL32), intent(out), optional, target :: s(:)
    real(REAL32), intent(in), optional :: rcond
    real(REAL32) :: local_rcond
    integer, intent(out), optional :: rank
    integer :: local_rank
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:)
    real(REAL32), pointer :: local_s(:), rwork(:)
    complex(REAL32) :: s_work(1)
    work => null()
    rwork => null()
    local_s => null()
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    local_info = 0
    local_rank = 0
    allocation_status = 0
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    if (present(s)) then
        if (size(s) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_s => s
    else
        allocate(local_s(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(rcond)) then
        local_rcond = rcond
    else
        local_rcond = -1.0_wp
    end if
    allocate(rwork(max(1,5*min(m,n))), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gelss(m, n, nrhs, a, lda, b, ldb, local_s, local_rcond, local_rank, &
                      s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gelss(m, n, nrhs, a, lda, b, ldb, local_s, local_rcond, local_rank, &
                          work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(s) .and. associated(local_s)) &
        deallocate(local_s, stat=deallocation_status)
    if (present(rank)) rank = local_rank
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gelss', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gelss:f77_gelss]].
!> See also: [[mfi_gelss]], [[f77_gelss]].
!> Computes the minimum-norm solution to a linear least squares problem
!> using the singular value decomposition.
pure subroutine mfi_zgelss(a, b, s, rcond, rank, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    real(REAL64), intent(out), optional, target :: s(:)
    real(REAL64), intent(in), optional :: rcond
    real(REAL64) :: local_rcond
    integer, intent(out), optional :: rank
    integer :: local_rank
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:)
    real(REAL64), pointer :: local_s(:), rwork(:)
    complex(REAL64) :: s_work(1)
    work => null()
    rwork => null()
    local_s => null()
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    local_info = 0
    local_rank = 0
    allocation_status = 0
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    if (present(s)) then
        if (size(s) < min(m,n)) then
            local_info = -1001
            goto 404
        end if
        local_s => s
    else
        allocate(local_s(min(m,n)), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(rcond)) then
        local_rcond = rcond
    else
        local_rcond = -1.0_wp
    end if
    allocate(rwork(max(1,5*min(m,n))), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gelss(m, n, nrhs, a, lda, b, ldb, local_s, local_rcond, local_rank, &
                      s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gelss(m, n, nrhs, a, lda, b, ldb, local_s, local_rcond, local_rank, &
                          work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(s) .and. associated(local_s)) &
        deallocate(local_s, stat=deallocation_status)
    if (present(rank)) rank = local_rank
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gelss', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gelst:f77_gelst]].
!> See also: [[mfi_gelst]], [[f77_gelst]].
!> Solves overdetermined or underdetermined linear systems using a QR or
!> LQ factorization: \( A X = B \) (TRANS = 'N'), \( A^T X = B \)
!> (TRANS = 'T', real routines) or \( A^H X = B \) (TRANS = 'C',
!> complex routines).
pure subroutine mfi_sgelst(a, b, trans, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    real(REAL32) :: s_work(1)
    work => null()
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_gelst(local_trans, m, n, nrhs, a, lda, b, ldb, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gelst(local_trans, m, n, nrhs, a, lda, b, ldb, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gelst', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gelst:f77_gelst]].
!> See also: [[mfi_gelst]], [[f77_gelst]].
!> Solves overdetermined or underdetermined linear systems using a QR or
!> LQ factorization: \( A X = B \) (TRANS = 'N'), \( A^T X = B \)
!> (TRANS = 'T', real routines) or \( A^H X = B \) (TRANS = 'C',
!> complex routines).
pure subroutine mfi_dgelst(a, b, trans, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    real(REAL64) :: s_work(1)
    work => null()
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_gelst(local_trans, m, n, nrhs, a, lda, b, ldb, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gelst(local_trans, m, n, nrhs, a, lda, b, ldb, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gelst', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gelst:f77_gelst]].
!> See also: [[mfi_gelst]], [[f77_gelst]].
!> Solves overdetermined or underdetermined linear systems using a QR or
!> LQ factorization: \( A X = B \) (TRANS = 'N'), \( A^T X = B \)
!> (TRANS = 'T', real routines) or \( A^H X = B \) (TRANS = 'C',
!> complex routines).
pure subroutine mfi_cgelst(a, b, trans, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:)
    complex(REAL32) :: s_work(1)
    work => null()
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_gelst(local_trans, m, n, nrhs, a, lda, b, ldb, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gelst(local_trans, m, n, nrhs, a, lda, b, ldb, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gelst', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gelst:f77_gelst]].
!> See also: [[mfi_gelst]], [[f77_gelst]].
!> Solves overdetermined or underdetermined linear systems using a QR or
!> LQ factorization: \( A X = B \) (TRANS = 'N'), \( A^T X = B \)
!> (TRANS = 'T', real routines) or \( A^H X = B \) (TRANS = 'C',
!> complex routines).
pure subroutine mfi_zgelst(a, b, trans, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:)
    complex(REAL64) :: s_work(1)
    work => null()
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_gelst(local_trans, m, n, nrhs, a, lda, b, ldb, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gelst(local_trans, m, n, nrhs, a, lda, b, ldb, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gelst', local_info)
    end if
end subroutine
!> Modern interface for [[f77_getsls:f77_getsls]].
!> See also: [[mfi_getsls]], [[f77_getsls]].
!> Solves overdetermined or underdetermined linear systems using a QR or
!> LQ factorization: \( A X = B \) (TRANS = 'N'), \( A^T X = B \)
!> (TRANS = 'T', real routines) or \( A^H X = B \) (TRANS = 'C',
!> complex routines).
pure subroutine mfi_sgetsls(a, b, trans, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    real(REAL32) :: s_work(1)
    work => null()
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_getsls(local_trans, m, n, nrhs, a, lda, b, ldb, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_getsls(local_trans, m, n, nrhs, a, lda, b, ldb, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getsls', local_info)
    end if
end subroutine
!> Modern interface for [[f77_getsls:f77_getsls]].
!> See also: [[mfi_getsls]], [[f77_getsls]].
!> Solves overdetermined or underdetermined linear systems using a QR or
!> LQ factorization: \( A X = B \) (TRANS = 'N'), \( A^T X = B \)
!> (TRANS = 'T', real routines) or \( A^H X = B \) (TRANS = 'C',
!> complex routines).
pure subroutine mfi_dgetsls(a, b, trans, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    real(REAL64) :: s_work(1)
    work => null()
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_getsls(local_trans, m, n, nrhs, a, lda, b, ldb, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_getsls(local_trans, m, n, nrhs, a, lda, b, ldb, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getsls', local_info)
    end if
end subroutine
!> Modern interface for [[f77_getsls:f77_getsls]].
!> See also: [[mfi_getsls]], [[f77_getsls]].
!> Solves overdetermined or underdetermined linear systems using a QR or
!> LQ factorization: \( A X = B \) (TRANS = 'N'), \( A^T X = B \)
!> (TRANS = 'T', real routines) or \( A^H X = B \) (TRANS = 'C',
!> complex routines).
pure subroutine mfi_cgetsls(a, b, trans, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:)
    complex(REAL32) :: s_work(1)
    work => null()
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_getsls(local_trans, m, n, nrhs, a, lda, b, ldb, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_getsls(local_trans, m, n, nrhs, a, lda, b, ldb, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getsls', local_info)
    end if
end subroutine
!> Modern interface for [[f77_getsls:f77_getsls]].
!> See also: [[mfi_getsls]], [[f77_getsls]].
!> Solves overdetermined or underdetermined linear systems using a QR or
!> LQ factorization: \( A X = B \) (TRANS = 'N'), \( A^T X = B \)
!> (TRANS = 'T', real routines) or \( A^H X = B \) (TRANS = 'C',
!> complex routines).
pure subroutine mfi_zgetsls(a, b, trans, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:)
    complex(REAL64) :: s_work(1)
    work => null()
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    ! Retrieve work array size
    lwork = -1
    call f77_getsls(local_trans, m, n, nrhs, a, lda, b, ldb, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_getsls(local_trans, m, n, nrhs, a, lda, b, ldb, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_getsls', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gelsy:f77_gelsy]].
!> See also: [[mfi_gelsy]], [[f77_gelsy]].
!> Computes the minimum-norm solution to a linear least squares problem
!> using a complete orthogonal factorization.
pure subroutine mfi_sgelsy(a, b, jpvt, rcond, rank, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    integer, intent(inout), optional, target :: jpvt(:)
    real(REAL32), intent(in), optional :: rcond
    real(REAL32) :: local_rcond
    integer, intent(out), optional :: rank
    integer :: local_rank
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    integer, pointer :: local_jpvt(:)
    real(REAL32), pointer :: work(:)
    real(REAL32), pointer :: rwork(:)
    real(REAL32) :: s_work(1)
    local_jpvt => null()
    work => null()
    rwork => null()
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    local_info = 0
    local_rank = 0
    allocation_status = 0
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    if (present(jpvt)) then
        if (size(jpvt) < n) then
            local_info = -1001
            goto 404
        end if
        local_jpvt => jpvt
    else
        allocate(local_jpvt(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        local_jpvt = 0
    end if
    if (present(rcond)) then
        local_rcond = rcond
    else
        local_rcond = epsilon(1.0_wp)*max(m,n)
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gelsy(m, n, nrhs, a, lda, b, ldb, local_jpvt, local_rcond, local_rank, &
                      s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gelsy(m, n, nrhs, a, lda, b, ldb, local_jpvt, local_rcond, local_rank, &
                          work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(jpvt) .and. associated(local_jpvt)) &
        deallocate(local_jpvt, stat=deallocation_status)
    if (present(rank)) rank = local_rank
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gelsy', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gelsy:f77_gelsy]].
!> See also: [[mfi_gelsy]], [[f77_gelsy]].
!> Computes the minimum-norm solution to a linear least squares problem
!> using a complete orthogonal factorization.
pure subroutine mfi_dgelsy(a, b, jpvt, rcond, rank, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    integer, intent(inout), optional, target :: jpvt(:)
    real(REAL64), intent(in), optional :: rcond
    real(REAL64) :: local_rcond
    integer, intent(out), optional :: rank
    integer :: local_rank
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    integer, pointer :: local_jpvt(:)
    real(REAL64), pointer :: work(:)
    real(REAL64), pointer :: rwork(:)
    real(REAL64) :: s_work(1)
    local_jpvt => null()
    work => null()
    rwork => null()
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    local_info = 0
    local_rank = 0
    allocation_status = 0
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    if (present(jpvt)) then
        if (size(jpvt) < n) then
            local_info = -1001
            goto 404
        end if
        local_jpvt => jpvt
    else
        allocate(local_jpvt(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        local_jpvt = 0
    end if
    if (present(rcond)) then
        local_rcond = rcond
    else
        local_rcond = epsilon(1.0_wp)*max(m,n)
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gelsy(m, n, nrhs, a, lda, b, ldb, local_jpvt, local_rcond, local_rank, &
                      s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gelsy(m, n, nrhs, a, lda, b, ldb, local_jpvt, local_rcond, local_rank, &
                          work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(jpvt) .and. associated(local_jpvt)) &
        deallocate(local_jpvt, stat=deallocation_status)
    if (present(rank)) rank = local_rank
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gelsy', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gelsy:f77_gelsy]].
!> See also: [[mfi_gelsy]], [[f77_gelsy]].
!> Computes the minimum-norm solution to a linear least squares problem
!> using a complete orthogonal factorization.
pure subroutine mfi_cgelsy(a, b, jpvt, rcond, rank, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    integer, intent(inout), optional, target :: jpvt(:)
    real(REAL32), intent(in), optional :: rcond
    real(REAL32) :: local_rcond
    integer, intent(out), optional :: rank
    integer :: local_rank
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    integer, pointer :: local_jpvt(:)
    complex(REAL32), pointer :: work(:)
    real(REAL32), pointer :: rwork(:)
    complex(REAL32) :: s_work(1)
    local_jpvt => null()
    work => null()
    rwork => null()
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    local_info = 0
    local_rank = 0
    allocation_status = 0
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    if (present(jpvt)) then
        if (size(jpvt) < n) then
            local_info = -1001
            goto 404
        end if
        local_jpvt => jpvt
    else
        allocate(local_jpvt(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        local_jpvt = 0
    end if
    if (present(rcond)) then
        local_rcond = rcond
    else
        local_rcond = epsilon(1.0_wp)*max(m,n)
    end if
    allocate(rwork(max(1,2*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gelsy(m, n, nrhs, a, lda, b, ldb, local_jpvt, local_rcond, local_rank, &
                      s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gelsy(m, n, nrhs, a, lda, b, ldb, local_jpvt, local_rcond, local_rank, &
                          work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(jpvt) .and. associated(local_jpvt)) &
        deallocate(local_jpvt, stat=deallocation_status)
    if (present(rank)) rank = local_rank
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gelsy', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gelsy:f77_gelsy]].
!> See also: [[mfi_gelsy]], [[f77_gelsy]].
!> Computes the minimum-norm solution to a linear least squares problem
!> using a complete orthogonal factorization.
pure subroutine mfi_zgelsy(a, b, jpvt, rcond, rank, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    integer, intent(inout), optional, target :: jpvt(:)
    real(REAL64), intent(in), optional :: rcond
    real(REAL64) :: local_rcond
    integer, intent(out), optional :: rank
    integer :: local_rank
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    integer, pointer :: local_jpvt(:)
    complex(REAL64), pointer :: work(:)
    real(REAL64), pointer :: rwork(:)
    complex(REAL64) :: s_work(1)
    local_jpvt => null()
    work => null()
    rwork => null()
    m = size(a,1)
    n = size(a,2)
    nrhs = size(b,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    local_info = 0
    local_rank = 0
    allocation_status = 0
    if (size(b,1) < max(m,n)) then
        local_info = -1001
        goto 404
    end if
    if (present(jpvt)) then
        if (size(jpvt) < n) then
            local_info = -1001
            goto 404
        end if
        local_jpvt => jpvt
    else
        allocate(local_jpvt(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
        local_jpvt = 0
    end if
    if (present(rcond)) then
        local_rcond = rcond
    else
        local_rcond = epsilon(1.0_wp)*max(m,n)
    end if
    allocate(rwork(max(1,2*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gelsy(m, n, nrhs, a, lda, b, ldb, local_jpvt, local_rcond, local_rank, &
                      s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gelsy(m, n, nrhs, a, lda, b, ldb, local_jpvt, local_rcond, local_rank, &
                          work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (.not. present(jpvt) .and. associated(local_jpvt)) &
        deallocate(local_jpvt, stat=deallocation_status)
    if (present(rank)) rank = local_rank
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gelsy', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gglse:f77_gglse]].
!> See also: [[mfi_gglse]], [[f77_gglse]].
!> Solves the linear equality-constrained least squares problem
!> minimize \( \| c - A x \|_2 \) subject to \( B x = d \).
pure subroutine mfi_sgglse(a, b, c, d, x, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    real(REAL32), intent(inout) :: c(:)
    real(REAL32), intent(inout) :: d(:)
    real(REAL32), intent(out) :: x(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, p, lda, ldb, lwork, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    real(REAL32) :: s_work(1)
    work => null()
    m = size(a,1)
    n = size(a,2)
    p = size(b,1)
    lda = max(1,m)
    ldb = max(1,p)

    ! Retrieve work array size
    lwork = -1
    call f77_gglse(m, n, p, a, lda, b, ldb, c, d, x, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, m + n + p, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gglse(m, n, p, a, lda, b, ldb, c, d, x, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gglse', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gglse:f77_gglse]].
!> See also: [[mfi_gglse]], [[f77_gglse]].
!> Solves the linear equality-constrained least squares problem
!> minimize \( \| c - A x \|_2 \) subject to \( B x = d \).
pure subroutine mfi_dgglse(a, b, c, d, x, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    real(REAL64), intent(inout) :: c(:)
    real(REAL64), intent(inout) :: d(:)
    real(REAL64), intent(out) :: x(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, p, lda, ldb, lwork, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    real(REAL64) :: s_work(1)
    work => null()
    m = size(a,1)
    n = size(a,2)
    p = size(b,1)
    lda = max(1,m)
    ldb = max(1,p)

    ! Retrieve work array size
    lwork = -1
    call f77_gglse(m, n, p, a, lda, b, ldb, c, d, x, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, m + n + p, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gglse(m, n, p, a, lda, b, ldb, c, d, x, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gglse', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gglse:f77_gglse]].
!> See also: [[mfi_gglse]], [[f77_gglse]].
!> Solves the linear equality-constrained least squares problem
!> minimize \( \| c - A x \|_2 \) subject to \( B x = d \).
pure subroutine mfi_cgglse(a, b, c, d, x, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    complex(REAL32), intent(inout) :: c(:)
    complex(REAL32), intent(inout) :: d(:)
    complex(REAL32), intent(out) :: x(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, p, lda, ldb, lwork, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:)
    complex(REAL32) :: s_work(1)
    work => null()
    m = size(a,1)
    n = size(a,2)
    p = size(b,1)
    lda = max(1,m)
    ldb = max(1,p)

    ! Retrieve work array size
    lwork = -1
    call f77_gglse(m, n, p, a, lda, b, ldb, c, d, x, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, m + n + p, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gglse(m, n, p, a, lda, b, ldb, c, d, x, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gglse', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gglse:f77_gglse]].
!> See also: [[mfi_gglse]], [[f77_gglse]].
!> Solves the linear equality-constrained least squares problem
!> minimize \( \| c - A x \|_2 \) subject to \( B x = d \).
pure subroutine mfi_zgglse(a, b, c, d, x, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    complex(REAL64), intent(inout) :: c(:)
    complex(REAL64), intent(inout) :: d(:)
    complex(REAL64), intent(out) :: x(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, p, lda, ldb, lwork, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:)
    complex(REAL64) :: s_work(1)
    work => null()
    m = size(a,1)
    n = size(a,2)
    p = size(b,1)
    lda = max(1,m)
    ldb = max(1,p)

    ! Retrieve work array size
    lwork = -1
    call f77_gglse(m, n, p, a, lda, b, ldb, c, d, x, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, m + n + p, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gglse(m, n, p, a, lda, b, ldb, c, d, x, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gglse', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ggglm:f77_ggglm]].
!> See also: [[mfi_ggglm]], [[f77_ggglm]].
!> Solves the general Gauss-Markov linear model
!> minimize \( \| y \|_2 \) subject to \( d = A x + B y \).
pure subroutine mfi_sggglm(a, b, d, x, y, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    real(REAL32), intent(inout) :: d(:)
    real(REAL32), intent(out) :: x(:)
    real(REAL32), intent(out) :: y(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, m, p, lda, ldb, lwork, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    real(REAL32) :: s_work(1)
    work => null()
    n = size(a,1)
    m = size(a,2)
    p = size(b,2)
    lda = max(1,n)
    ldb = max(1,n)
    if (size(b,1) < n) then
        local_info = -1001
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ggglm(n, m, p, a, lda, b, ldb, d, x, y, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ggglm(n, m, p, a, lda, b, ldb, d, x, y, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggglm', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ggglm:f77_ggglm]].
!> See also: [[mfi_ggglm]], [[f77_ggglm]].
!> Solves the general Gauss-Markov linear model
!> minimize \( \| y \|_2 \) subject to \( d = A x + B y \).
pure subroutine mfi_dggglm(a, b, d, x, y, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    real(REAL64), intent(inout) :: d(:)
    real(REAL64), intent(out) :: x(:)
    real(REAL64), intent(out) :: y(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, m, p, lda, ldb, lwork, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    real(REAL64) :: s_work(1)
    work => null()
    n = size(a,1)
    m = size(a,2)
    p = size(b,2)
    lda = max(1,n)
    ldb = max(1,n)
    if (size(b,1) < n) then
        local_info = -1001
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ggglm(n, m, p, a, lda, b, ldb, d, x, y, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ggglm(n, m, p, a, lda, b, ldb, d, x, y, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggglm', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ggglm:f77_ggglm]].
!> See also: [[mfi_ggglm]], [[f77_ggglm]].
!> Solves the general Gauss-Markov linear model
!> minimize \( \| y \|_2 \) subject to \( d = A x + B y \).
pure subroutine mfi_cggglm(a, b, d, x, y, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    complex(REAL32), intent(inout) :: d(:)
    complex(REAL32), intent(out) :: x(:)
    complex(REAL32), intent(out) :: y(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, m, p, lda, ldb, lwork, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:)
    complex(REAL32) :: s_work(1)
    work => null()
    n = size(a,1)
    m = size(a,2)
    p = size(b,2)
    lda = max(1,n)
    ldb = max(1,n)
    if (size(b,1) < n) then
        local_info = -1001
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ggglm(n, m, p, a, lda, b, ldb, d, x, y, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ggglm(n, m, p, a, lda, b, ldb, d, x, y, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggglm', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ggglm:f77_ggglm]].
!> See also: [[mfi_ggglm]], [[f77_ggglm]].
!> Solves the general Gauss-Markov linear model
!> minimize \( \| y \|_2 \) subject to \( d = A x + B y \).
pure subroutine mfi_zggglm(a, b, d, x, y, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    complex(REAL64), intent(inout) :: d(:)
    complex(REAL64), intent(out) :: x(:)
    complex(REAL64), intent(out) :: y(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, m, p, lda, ldb, lwork, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:)
    complex(REAL64) :: s_work(1)
    work => null()
    n = size(a,1)
    m = size(a,2)
    p = size(b,2)
    lda = max(1,n)
    ldb = max(1,n)
    if (size(b,1) < n) then
        local_info = -1001
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ggglm(n, m, p, a, lda, b, ldb, d, x, y, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ggglm(n, m, p, a, lda, b, ldb, d, x, y, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggglm', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geev:f77_geev]].
!> See also: [[mfi_geev]], [[f77_geev]].
!> Computes eigenvalues and, optionally, left and/or right eigenvectors of
!> a general matrix. For real types the eigenvalues are returned as
!> `wr` (real part) and `wi` (imaginary part); for complex types as `w`.
!>
!> `A` is overwritten. `vl`/`vr` are computed only when present and must be
!> at least `n x n`; for real types the eigenvectors of a conjugate pair
!> `wr(j) +/- i wi(j)` are stored packed: column `j` holds the real part and
!> column `j+1` the imaginary part.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the QR algorithm failed to converge); MFI's own errors are
!> `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_sgeev(a, wr, wi, vl, vr, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out) :: wr(:)
    real(REAL32), intent(out) :: wi(:)
    real(REAL32), intent(out), optional, target :: vl(:,:), vr(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobvl, jobvr
    integer :: n, lda, ldvl, ldvr, lwork, allocation_status, deallocation_status
    real(REAL32), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    real(REAL32), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    local_vl => null()
    local_vr => null()
    work => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    local_info = 0
    if (size(a,1) < n) then
        local_info = -1001
        goto 404
    end if
    allocation_status = 0
    if (size(wr) < n .or. size(wi) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvl = 'V'
        local_vl => vl
        ldvl = max(1,size(vl,1))
    else
        jobvl = 'N'
        local_vl => l_a2
        ldvl = 1
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvr = 'V'
        local_vr => vr
        ldvr = max(1,size(vr,1))
    else
        jobvr = 'N'
        local_vr => l_b2
        ldvr = 1
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_geev(jobvl, jobvr, n, a, lda, wr, wi, local_vl, ldvl, local_vr, ldvr, &
                      s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_geev(jobvl, jobvr, n, a, lda, wr, wi, local_vl, ldvl, local_vr, ldvr, &
                          work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geev:f77_geev]].
!> See also: [[mfi_geev]], [[f77_geev]].
!> Computes eigenvalues and, optionally, left and/or right eigenvectors of
!> a general matrix. For real types the eigenvalues are returned as
!> `wr` (real part) and `wi` (imaginary part); for complex types as `w`.
!>
!> `A` is overwritten. `vl`/`vr` are computed only when present and must be
!> at least `n x n`; for real types the eigenvectors of a conjugate pair
!> `wr(j) +/- i wi(j)` are stored packed: column `j` holds the real part and
!> column `j+1` the imaginary part.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the QR algorithm failed to converge); MFI's own errors are
!> `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_dgeev(a, wr, wi, vl, vr, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out) :: wr(:)
    real(REAL64), intent(out) :: wi(:)
    real(REAL64), intent(out), optional, target :: vl(:,:), vr(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobvl, jobvr
    integer :: n, lda, ldvl, ldvr, lwork, allocation_status, deallocation_status
    real(REAL64), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    real(REAL64), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    local_vl => null()
    local_vr => null()
    work => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    local_info = 0
    if (size(a,1) < n) then
        local_info = -1001
        goto 404
    end if
    allocation_status = 0
    if (size(wr) < n .or. size(wi) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvl = 'V'
        local_vl => vl
        ldvl = max(1,size(vl,1))
    else
        jobvl = 'N'
        local_vl => l_a2
        ldvl = 1
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvr = 'V'
        local_vr => vr
        ldvr = max(1,size(vr,1))
    else
        jobvr = 'N'
        local_vr => l_b2
        ldvr = 1
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_geev(jobvl, jobvr, n, a, lda, wr, wi, local_vl, ldvl, local_vr, ldvr, &
                      s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_geev(jobvl, jobvr, n, a, lda, wr, wi, local_vl, ldvl, local_vr, ldvr, &
                          work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geev:f77_geev]].
!> See also: [[mfi_geev]], [[f77_geev]].
!> Computes eigenvalues and, optionally, left and/or right eigenvectors of
!> a general matrix. For real types the eigenvalues are returned as
!> `wr` (real part) and `wi` (imaginary part); for complex types as `w`.
!>
!> `A` is overwritten. `vl`/`vr` are computed only when present and must be
!> at least `n x n`; for real types the eigenvectors of a conjugate pair
!> `wr(j) +/- i wi(j)` are stored packed: column `j` holds the real part and
!> column `j+1` the imaginary part.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the QR algorithm failed to converge); MFI's own errors are
!> `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_cgeev(a, w, vl, vr, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(out) :: w(:)
    complex(REAL32), intent(out), optional, target :: vl(:,:), vr(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobvl, jobvr
    integer :: n, lda, ldvl, ldvr, lwork, allocation_status, deallocation_status
    complex(REAL32), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    complex(REAL32), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    real(REAL32), pointer :: rwork(:)
    local_vl => null()
    local_vr => null()
    work => null()
    rwork => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    local_info = 0
    if (size(a,1) < n) then
        local_info = -1001
        goto 404
    end if
    allocation_status = 0
    if (size(w) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvl = 'V'
        local_vl => vl
        ldvl = max(1,size(vl,1))
    else
        jobvl = 'N'
        local_vl => l_a2
        ldvl = 1
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvr = 'V'
        local_vr => vr
        ldvr = max(1,size(vr,1))
    else
        jobvr = 'N'
        local_vr => l_b2
        ldvr = 1
    end if
    allocate(rwork(max(1,2*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_geev(jobvl, jobvr, n, a, lda, w, local_vl, ldvl, local_vr, ldvr, &
                      s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_geev(jobvl, jobvr, n, a, lda, w, local_vl, ldvl, local_vr, ldvr, &
                          work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_geev:f77_geev]].
!> See also: [[mfi_geev]], [[f77_geev]].
!> Computes eigenvalues and, optionally, left and/or right eigenvectors of
!> a general matrix. For real types the eigenvalues are returned as
!> `wr` (real part) and `wi` (imaginary part); for complex types as `w`.
!>
!> `A` is overwritten. `vl`/`vr` are computed only when present and must be
!> at least `n x n`; for real types the eigenvectors of a conjugate pair
!> `wr(j) +/- i wi(j)` are stored packed: column `j` holds the real part and
!> column `j+1` the imaginary part.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the QR algorithm failed to converge); MFI's own errors are
!> `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_zgeev(a, w, vl, vr, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(out) :: w(:)
    complex(REAL64), intent(out), optional, target :: vl(:,:), vr(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobvl, jobvr
    integer :: n, lda, ldvl, ldvr, lwork, allocation_status, deallocation_status
    complex(REAL64), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    complex(REAL64), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    real(REAL64), pointer :: rwork(:)
    local_vl => null()
    local_vr => null()
    work => null()
    rwork => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    local_info = 0
    if (size(a,1) < n) then
        local_info = -1001
        goto 404
    end if
    allocation_status = 0
    if (size(w) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvl = 'V'
        local_vl => vl
        ldvl = max(1,size(vl,1))
    else
        jobvl = 'N'
        local_vl => l_a2
        ldvl = 1
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvr = 'V'
        local_vr => vr
        ldvr = max(1,size(vr,1))
    else
        jobvr = 'N'
        local_vr => l_b2
        ldvr = 1
    end if
    allocate(rwork(max(1,2*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_geev(jobvl, jobvr, n, a, lda, w, local_vl, ldvl, local_vr, ldvr, &
                      s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_geev(jobvl, jobvr, n, a, lda, w, local_vl, ldvl, local_vr, ldvr, &
                          work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_geev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ggev:f77_ggev]].
!> See also: [[mfi_ggev]], [[f77_ggev]].
!> Computes eigenvalues and, optionally, left and/or right eigenvectors of
!> the generalized eigenproblem \( A x = \lambda B x \). For real types the
!> eigenvalues are \( (alphar(j) + i alphai(j)) / beta(j) \), returned via
!> `alphar`/`alphai`/`beta`; for complex types they are `alpha(j) / beta(j)`.
!> `beta(j)` may be zero (infinite eigenvalue) when B is singular - check it
!> before dividing.
!>
!> `A` and `B` are overwritten. `vl`/`vr` are computed only when present and
!> must be at least `n x n`. For real types, when `alphai(j) > 0` the
!> eigenvector is stored packed: column `j` holds the real part and column
!> `j+1` the imaginary part.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the QZ iteration failed); MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_sggev(a, b, alphar, alphai, beta, vl, vr, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    real(REAL32), intent(out) :: alphar(:)
    real(REAL32), intent(out) :: alphai(:)
    real(REAL32), intent(out) :: beta(:)
    real(REAL32), intent(out), optional, target :: vl(:,:), vr(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobvl, jobvr
    integer :: n, lda, ldb, ldvl, ldvr, lwork, allocation_status, deallocation_status
    real(REAL32), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    real(REAL32), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    local_vl => null()
    local_vr => null()
    work => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    local_info = 0
    allocation_status = 0
    if (size(a,1) < n .or. size(b,1) < n .or. size(b,2) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(alphar) < n .or. size(alphai) < n .or. size(beta) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvl = 'V'
        local_vl => vl
        ldvl = max(1,size(vl,1))
    else
        jobvl = 'N'
        local_vl => l_a2
        ldvl = 1
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvr = 'V'
        local_vr => vr
        ldvr = max(1,size(vr,1))
    else
        jobvr = 'N'
        local_vr => l_b2
        ldvr = 1
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ggev(jobvl, jobvr, n, a, lda, b, ldb, alphar, alphai, beta, local_vl, ldvl, local_vr, ldvr, &
                      s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ggev(jobvl, jobvr, n, a, lda, b, ldb, alphar, alphai, beta, local_vl, ldvl, local_vr, ldvr, &
                          work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ggev:f77_ggev]].
!> See also: [[mfi_ggev]], [[f77_ggev]].
!> Computes eigenvalues and, optionally, left and/or right eigenvectors of
!> the generalized eigenproblem \( A x = \lambda B x \). For real types the
!> eigenvalues are \( (alphar(j) + i alphai(j)) / beta(j) \), returned via
!> `alphar`/`alphai`/`beta`; for complex types they are `alpha(j) / beta(j)`.
!> `beta(j)` may be zero (infinite eigenvalue) when B is singular - check it
!> before dividing.
!>
!> `A` and `B` are overwritten. `vl`/`vr` are computed only when present and
!> must be at least `n x n`. For real types, when `alphai(j) > 0` the
!> eigenvector is stored packed: column `j` holds the real part and column
!> `j+1` the imaginary part.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the QZ iteration failed); MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_dggev(a, b, alphar, alphai, beta, vl, vr, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    real(REAL64), intent(out) :: alphar(:)
    real(REAL64), intent(out) :: alphai(:)
    real(REAL64), intent(out) :: beta(:)
    real(REAL64), intent(out), optional, target :: vl(:,:), vr(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobvl, jobvr
    integer :: n, lda, ldb, ldvl, ldvr, lwork, allocation_status, deallocation_status
    real(REAL64), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    real(REAL64), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    local_vl => null()
    local_vr => null()
    work => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    local_info = 0
    allocation_status = 0
    if (size(a,1) < n .or. size(b,1) < n .or. size(b,2) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(alphar) < n .or. size(alphai) < n .or. size(beta) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvl = 'V'
        local_vl => vl
        ldvl = max(1,size(vl,1))
    else
        jobvl = 'N'
        local_vl => l_a2
        ldvl = 1
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvr = 'V'
        local_vr => vr
        ldvr = max(1,size(vr,1))
    else
        jobvr = 'N'
        local_vr => l_b2
        ldvr = 1
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ggev(jobvl, jobvr, n, a, lda, b, ldb, alphar, alphai, beta, local_vl, ldvl, local_vr, ldvr, &
                      s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ggev(jobvl, jobvr, n, a, lda, b, ldb, alphar, alphai, beta, local_vl, ldvl, local_vr, ldvr, &
                          work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ggev:f77_ggev]].
!> See also: [[mfi_ggev]], [[f77_ggev]].
!> Computes eigenvalues and, optionally, left and/or right eigenvectors of
!> the generalized eigenproblem \( A x = \lambda B x \). For real types the
!> eigenvalues are \( (alphar(j) + i alphai(j)) / beta(j) \), returned via
!> `alphar`/`alphai`/`beta`; for complex types they are `alpha(j) / beta(j)`.
!> `beta(j)` may be zero (infinite eigenvalue) when B is singular - check it
!> before dividing.
!>
!> `A` and `B` are overwritten. `vl`/`vr` are computed only when present and
!> must be at least `n x n`. For real types, when `alphai(j) > 0` the
!> eigenvector is stored packed: column `j` holds the real part and column
!> `j+1` the imaginary part.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the QZ iteration failed); MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_cggev(a, b, alpha, beta, vl, vr, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    complex(REAL32), intent(out) :: alpha(:)
    complex(REAL32), intent(out) :: beta(:)
    complex(REAL32), intent(out), optional, target :: vl(:,:), vr(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobvl, jobvr
    integer :: n, lda, ldb, ldvl, ldvr, lwork, allocation_status, deallocation_status
    complex(REAL32), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    complex(REAL32), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    real(REAL32), pointer :: rwork(:)
    local_vl => null()
    local_vr => null()
    work => null()
    rwork => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    local_info = 0
    allocation_status = 0
    if (size(a,1) < n .or. size(b,1) < n .or. size(b,2) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(alpha) < n .or. size(beta) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvl = 'V'
        local_vl => vl
        ldvl = max(1,size(vl,1))
    else
        jobvl = 'N'
        local_vl => l_a2
        ldvl = 1
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvr = 'V'
        local_vr => vr
        ldvr = max(1,size(vr,1))
    else
        jobvr = 'N'
        local_vr => l_b2
        ldvr = 1
    end if
    allocate(rwork(max(1,8*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ggev(jobvl, jobvr, n, a, lda, b, ldb, alpha, beta, local_vl, ldvl, local_vr, ldvr, &
                      s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ggev(jobvl, jobvr, n, a, lda, b, ldb, alpha, beta, local_vl, ldvl, local_vr, ldvr, &
                          work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ggev:f77_ggev]].
!> See also: [[mfi_ggev]], [[f77_ggev]].
!> Computes eigenvalues and, optionally, left and/or right eigenvectors of
!> the generalized eigenproblem \( A x = \lambda B x \). For real types the
!> eigenvalues are \( (alphar(j) + i alphai(j)) / beta(j) \), returned via
!> `alphar`/`alphai`/`beta`; for complex types they are `alpha(j) / beta(j)`.
!> `beta(j)` may be zero (infinite eigenvalue) when B is singular - check it
!> before dividing.
!>
!> `A` and `B` are overwritten. `vl`/`vr` are computed only when present and
!> must be at least `n x n`. For real types, when `alphai(j) > 0` the
!> eigenvector is stored packed: column `j` holds the real part and column
!> `j+1` the imaginary part.
!>
!> `info` follows the LAPACK convention (negative: invalid argument,
!> positive: the QZ iteration failed); MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_zggev(a, b, alpha, beta, vl, vr, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    complex(REAL64), intent(out) :: alpha(:)
    complex(REAL64), intent(out) :: beta(:)
    complex(REAL64), intent(out), optional, target :: vl(:,:), vr(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobvl, jobvr
    integer :: n, lda, ldb, ldvl, ldvr, lwork, allocation_status, deallocation_status
    complex(REAL64), target :: s_work(1), l_a2(1,1), l_b2(1,1)
    complex(REAL64), pointer :: local_vl(:,:), local_vr(:,:), work(:)
    real(REAL64), pointer :: rwork(:)
    local_vl => null()
    local_vr => null()
    work => null()
    rwork => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    local_info = 0
    allocation_status = 0
    if (size(a,1) < n .or. size(b,1) < n .or. size(b,2) < n) then
        local_info = -1001
        goto 404
    end if
    if (size(alpha) < n .or. size(beta) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(vl)) then
        if (size(vl,1) < n .or. size(vl,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvl = 'V'
        local_vl => vl
        ldvl = max(1,size(vl,1))
    else
        jobvl = 'N'
        local_vl => l_a2
        ldvl = 1
    end if
    if (present(vr)) then
        if (size(vr,1) < n .or. size(vr,2) < n) then
            local_info = -1001
            goto 404
        end if
        jobvr = 'V'
        local_vr => vr
        ldvr = max(1,size(vr,1))
    else
        jobvr = 'N'
        local_vr => l_b2
        ldvr = 1
    end if
    allocate(rwork(max(1,8*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_ggev(jobvl, jobvr, n, a, lda, b, ldb, alpha, beta, local_vl, ldvl, local_vr, ldvr, &
                      s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ggev(jobvl, jobvr, n, a, lda, b, ldb, alpha, beta, local_vl, ldvl, local_vr, ldvr, &
                          work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ggev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gesdd:f77_gesdd]].
!> See also: [[mfi_gesdd]], [[f77_gesdd]].
!> Computes the singular value decomposition using a divide and conquer
!> algorithm: \( A = U \Sigma V^T \) ( \( V^H \) for complex types).
!>
!> `jobz` selects how much is computed (default `'N'`):
!> - `'N'`: singular values only (`u`/`vt` are ignored)
!> - `'A'`: all of `U` (`m x m`) and `VT` (`n x n`)
!> - `'S'`: the first `min(m,n)` singular vectors (`U` is `m x min(m,n)`,
!>   `VT` is `min(m,n) x n`)
!> - `'O'`: if `m >= n`, the first `n` columns of `U` overwrite `A` and
!>   `VT` (`n x n`) is returned; if `m < n`, the first `m` rows of `V^H`
!>   overwrite `A` and `U` (`m x m`) is returned
!>
!> `A` is overwritten. `info` follows the LAPACK convention (negative:
!> invalid argument, positive: SVD did not converge); MFI's own errors use
!> `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_sgesdd(a, s, u, vt, jobz, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out) :: s(:)
    real(REAL32), intent(out), optional, target :: u(:,:), vt(:,:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, ldu, ldvt, lwork, minmn, allocation_status, deallocation_status
    real(REAL32), target  :: s_work(1), l_a2(1,1), l_b2(1,1)
    real(REAL32), pointer :: local_u(:,:), local_vt(:,:), work(:)
    real(REAL32), pointer :: rwork(:)
    integer, pointer :: iwork(:)
    logical :: job_a, job_s, job_o
    local_u => null()
    local_vt => null()
    work => null()
    rwork => null()
    iwork => null()
    m = size(a,1)
    n = size(a,2)
    minmn = min(m,n)
    lda = max(1,size(a,1))
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (index('NnAaSsOo', local_jobz) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(s) < minmn) then
        local_info = -1001
        goto 404
    end if
    job_a = local_jobz == 'A' .or. local_jobz == 'a'
    job_s = local_jobz == 'S' .or. local_jobz == 's'
    job_o = local_jobz == 'O' .or. local_jobz == 'o'

    ! U is written for 'A'/'S', and for 'O' when M < N
    if (present(u)) then
        if ((job_a .and. (size(u,1) < max(1,m) .or. size(u,2) < m)) .or. &
            (job_s .and. (size(u,1) < max(1,m) .or. size(u,2) < minmn)) .or. &
            (job_o .and. m < n .and. (size(u,1) < max(1,m) .or. size(u,2) < m))) then
            local_info = -1001
            goto 404
        end if
        local_u => u
        ldu = max(1,size(u,1))
    else
        if (job_a .or. job_s .or. (job_o .and. m < n)) then
            local_info = -1001
            goto 404
        end if
        local_u => l_a2
        ldu = 1
    end if

    ! VT is written for 'A'/'S', and for 'O' when M >= N
    if (present(vt)) then
        if ((job_a .and. (size(vt,1) < max(1,n) .or. size(vt,2) < n)) .or. &
            (job_s .and. (size(vt,1) < minmn .or. size(vt,2) < n)) .or. &
            (job_o .and. m >= n .and. (size(vt,1) < max(1,n) .or. size(vt,2) < n))) then
            local_info = -1001
            goto 404
        end if
        local_vt => vt
        ldvt = max(1,size(vt,1))
    else
        if (job_a .or. job_s .or. (job_o .and. m >= n)) then
            local_info = -1001
            goto 404
        end if
        local_vt => l_b2
        ldvt = 1
    end if

    allocate(iwork(max(1,8*minmn)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gesdd(local_jobz, m, n, a, lda, s, local_u, ldu, local_vt, ldvt, &
                      s_work, lwork, iwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gesdd(local_jobz, m, n, a, lda, s, local_u, ldu, local_vt, ldvt, &
                          work, lwork, iwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gesdd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gesdd:f77_gesdd]].
!> See also: [[mfi_gesdd]], [[f77_gesdd]].
!> Computes the singular value decomposition using a divide and conquer
!> algorithm: \( A = U \Sigma V^T \) ( \( V^H \) for complex types).
!>
!> `jobz` selects how much is computed (default `'N'`):
!> - `'N'`: singular values only (`u`/`vt` are ignored)
!> - `'A'`: all of `U` (`m x m`) and `VT` (`n x n`)
!> - `'S'`: the first `min(m,n)` singular vectors (`U` is `m x min(m,n)`,
!>   `VT` is `min(m,n) x n`)
!> - `'O'`: if `m >= n`, the first `n` columns of `U` overwrite `A` and
!>   `VT` (`n x n`) is returned; if `m < n`, the first `m` rows of `V^H`
!>   overwrite `A` and `U` (`m x m`) is returned
!>
!> `A` is overwritten. `info` follows the LAPACK convention (negative:
!> invalid argument, positive: SVD did not converge); MFI's own errors use
!> `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_dgesdd(a, s, u, vt, jobz, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out) :: s(:)
    real(REAL64), intent(out), optional, target :: u(:,:), vt(:,:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, ldu, ldvt, lwork, minmn, allocation_status, deallocation_status
    real(REAL64), target  :: s_work(1), l_a2(1,1), l_b2(1,1)
    real(REAL64), pointer :: local_u(:,:), local_vt(:,:), work(:)
    real(REAL64), pointer :: rwork(:)
    integer, pointer :: iwork(:)
    logical :: job_a, job_s, job_o
    local_u => null()
    local_vt => null()
    work => null()
    rwork => null()
    iwork => null()
    m = size(a,1)
    n = size(a,2)
    minmn = min(m,n)
    lda = max(1,size(a,1))
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (index('NnAaSsOo', local_jobz) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(s) < minmn) then
        local_info = -1001
        goto 404
    end if
    job_a = local_jobz == 'A' .or. local_jobz == 'a'
    job_s = local_jobz == 'S' .or. local_jobz == 's'
    job_o = local_jobz == 'O' .or. local_jobz == 'o'

    ! U is written for 'A'/'S', and for 'O' when M < N
    if (present(u)) then
        if ((job_a .and. (size(u,1) < max(1,m) .or. size(u,2) < m)) .or. &
            (job_s .and. (size(u,1) < max(1,m) .or. size(u,2) < minmn)) .or. &
            (job_o .and. m < n .and. (size(u,1) < max(1,m) .or. size(u,2) < m))) then
            local_info = -1001
            goto 404
        end if
        local_u => u
        ldu = max(1,size(u,1))
    else
        if (job_a .or. job_s .or. (job_o .and. m < n)) then
            local_info = -1001
            goto 404
        end if
        local_u => l_a2
        ldu = 1
    end if

    ! VT is written for 'A'/'S', and for 'O' when M >= N
    if (present(vt)) then
        if ((job_a .and. (size(vt,1) < max(1,n) .or. size(vt,2) < n)) .or. &
            (job_s .and. (size(vt,1) < minmn .or. size(vt,2) < n)) .or. &
            (job_o .and. m >= n .and. (size(vt,1) < max(1,n) .or. size(vt,2) < n))) then
            local_info = -1001
            goto 404
        end if
        local_vt => vt
        ldvt = max(1,size(vt,1))
    else
        if (job_a .or. job_s .or. (job_o .and. m >= n)) then
            local_info = -1001
            goto 404
        end if
        local_vt => l_b2
        ldvt = 1
    end if

    allocate(iwork(max(1,8*minmn)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gesdd(local_jobz, m, n, a, lda, s, local_u, ldu, local_vt, ldvt, &
                      s_work, lwork, iwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gesdd(local_jobz, m, n, a, lda, s, local_u, ldu, local_vt, ldvt, &
                          work, lwork, iwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gesdd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gesdd:f77_gesdd]].
!> See also: [[mfi_gesdd]], [[f77_gesdd]].
!> Computes the singular value decomposition using a divide and conquer
!> algorithm: \( A = U \Sigma V^T \) ( \( V^H \) for complex types).
!>
!> `jobz` selects how much is computed (default `'N'`):
!> - `'N'`: singular values only (`u`/`vt` are ignored)
!> - `'A'`: all of `U` (`m x m`) and `VT` (`n x n`)
!> - `'S'`: the first `min(m,n)` singular vectors (`U` is `m x min(m,n)`,
!>   `VT` is `min(m,n) x n`)
!> - `'O'`: if `m >= n`, the first `n` columns of `U` overwrite `A` and
!>   `VT` (`n x n`) is returned; if `m < n`, the first `m` rows of `V^H`
!>   overwrite `A` and `U` (`m x m`) is returned
!>
!> `A` is overwritten. `info` follows the LAPACK convention (negative:
!> invalid argument, positive: SVD did not converge); MFI's own errors use
!> `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_cgesdd(a, s, u, vt, jobz, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out) :: s(:)
    complex(REAL32), intent(out), optional, target :: u(:,:), vt(:,:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, ldu, ldvt, lwork, minmn, allocation_status, deallocation_status
    integer :: lrwork
    complex(REAL32), target  :: s_work(1), l_a2(1,1), l_b2(1,1)
    complex(REAL32), pointer :: local_u(:,:), local_vt(:,:), work(:)
    real(REAL32), pointer :: rwork(:)
    integer, pointer :: iwork(:)
    logical :: job_a, job_s, job_o
    local_u => null()
    local_vt => null()
    work => null()
    rwork => null()
    iwork => null()
    m = size(a,1)
    n = size(a,2)
    minmn = min(m,n)
    lda = max(1,size(a,1))
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (index('NnAaSsOo', local_jobz) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(s) < minmn) then
        local_info = -1001
        goto 404
    end if
    job_a = local_jobz == 'A' .or. local_jobz == 'a'
    job_s = local_jobz == 'S' .or. local_jobz == 's'
    job_o = local_jobz == 'O' .or. local_jobz == 'o'

    ! U is written for 'A'/'S', and for 'O' when M < N
    if (present(u)) then
        if ((job_a .and. (size(u,1) < max(1,m) .or. size(u,2) < m)) .or. &
            (job_s .and. (size(u,1) < max(1,m) .or. size(u,2) < minmn)) .or. &
            (job_o .and. m < n .and. (size(u,1) < max(1,m) .or. size(u,2) < m))) then
            local_info = -1001
            goto 404
        end if
        local_u => u
        ldu = max(1,size(u,1))
    else
        if (job_a .or. job_s .or. (job_o .and. m < n)) then
            local_info = -1001
            goto 404
        end if
        local_u => l_a2
        ldu = 1
    end if

    ! VT is written for 'A'/'S', and for 'O' when M >= N
    if (present(vt)) then
        if ((job_a .and. (size(vt,1) < max(1,n) .or. size(vt,2) < n)) .or. &
            (job_s .and. (size(vt,1) < minmn .or. size(vt,2) < n)) .or. &
            (job_o .and. m >= n .and. (size(vt,1) < max(1,n) .or. size(vt,2) < n))) then
            local_info = -1001
            goto 404
        end if
        local_vt => vt
        ldvt = max(1,size(vt,1))
    else
        if (job_a .or. job_s .or. (job_o .and. m >= n)) then
            local_info = -1001
            goto 404
        end if
        local_vt => l_b2
        ldvt = 1
    end if

    allocate(iwork(max(1,8*minmn)), stat=allocation_status)
    if (allocation_status == 0) then
        lrwork = max(1, 5*minmn*minmn + 7*minmn, &
                       2*max(m,n)*minmn + 2*minmn*minmn + minmn)
        allocate(rwork(lrwork), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gesdd(local_jobz, m, n, a, lda, s, local_u, ldu, local_vt, ldvt, &
                      s_work, lwork, rwork, iwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gesdd(local_jobz, m, n, a, lda, s, local_u, ldu, local_vt, ldvt, &
                          work, lwork, rwork, iwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gesdd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gesdd:f77_gesdd]].
!> See also: [[mfi_gesdd]], [[f77_gesdd]].
!> Computes the singular value decomposition using a divide and conquer
!> algorithm: \( A = U \Sigma V^T \) ( \( V^H \) for complex types).
!>
!> `jobz` selects how much is computed (default `'N'`):
!> - `'N'`: singular values only (`u`/`vt` are ignored)
!> - `'A'`: all of `U` (`m x m`) and `VT` (`n x n`)
!> - `'S'`: the first `min(m,n)` singular vectors (`U` is `m x min(m,n)`,
!>   `VT` is `min(m,n) x n`)
!> - `'O'`: if `m >= n`, the first `n` columns of `U` overwrite `A` and
!>   `VT` (`n x n`) is returned; if `m < n`, the first `m` rows of `V^H`
!>   overwrite `A` and `U` (`m x m`) is returned
!>
!> `A` is overwritten. `info` follows the LAPACK convention (negative:
!> invalid argument, positive: SVD did not converge); MFI's own errors use
!> `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_zgesdd(a, s, u, vt, jobz, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out) :: s(:)
    complex(REAL64), intent(out), optional, target :: u(:,:), vt(:,:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, ldu, ldvt, lwork, minmn, allocation_status, deallocation_status
    integer :: lrwork
    complex(REAL64), target  :: s_work(1), l_a2(1,1), l_b2(1,1)
    complex(REAL64), pointer :: local_u(:,:), local_vt(:,:), work(:)
    real(REAL64), pointer :: rwork(:)
    integer, pointer :: iwork(:)
    logical :: job_a, job_s, job_o
    local_u => null()
    local_vt => null()
    work => null()
    rwork => null()
    iwork => null()
    m = size(a,1)
    n = size(a,2)
    minmn = min(m,n)
    lda = max(1,size(a,1))
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (index('NnAaSsOo', local_jobz) == 0) then
        local_info = -1001
        goto 404
    end if
    if (size(s) < minmn) then
        local_info = -1001
        goto 404
    end if
    job_a = local_jobz == 'A' .or. local_jobz == 'a'
    job_s = local_jobz == 'S' .or. local_jobz == 's'
    job_o = local_jobz == 'O' .or. local_jobz == 'o'

    ! U is written for 'A'/'S', and for 'O' when M < N
    if (present(u)) then
        if ((job_a .and. (size(u,1) < max(1,m) .or. size(u,2) < m)) .or. &
            (job_s .and. (size(u,1) < max(1,m) .or. size(u,2) < minmn)) .or. &
            (job_o .and. m < n .and. (size(u,1) < max(1,m) .or. size(u,2) < m))) then
            local_info = -1001
            goto 404
        end if
        local_u => u
        ldu = max(1,size(u,1))
    else
        if (job_a .or. job_s .or. (job_o .and. m < n)) then
            local_info = -1001
            goto 404
        end if
        local_u => l_a2
        ldu = 1
    end if

    ! VT is written for 'A'/'S', and for 'O' when M >= N
    if (present(vt)) then
        if ((job_a .and. (size(vt,1) < max(1,n) .or. size(vt,2) < n)) .or. &
            (job_s .and. (size(vt,1) < minmn .or. size(vt,2) < n)) .or. &
            (job_o .and. m >= n .and. (size(vt,1) < max(1,n) .or. size(vt,2) < n))) then
            local_info = -1001
            goto 404
        end if
        local_vt => vt
        ldvt = max(1,size(vt,1))
    else
        if (job_a .or. job_s .or. (job_o .and. m >= n)) then
            local_info = -1001
            goto 404
        end if
        local_vt => l_b2
        ldvt = 1
    end if

    allocate(iwork(max(1,8*minmn)), stat=allocation_status)
    if (allocation_status == 0) then
        lrwork = max(1, 5*minmn*minmn + 7*minmn, &
                       2*max(m,n)*minmn + 2*minmn*minmn + minmn)
        allocate(rwork(lrwork), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_gesdd(local_jobz, m, n, a, lda, s, local_u, ldu, local_vt, ldvt, &
                      s_work, lwork, rwork, iwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gesdd(local_jobz, m, n, a, lda, s, local_u, ldu, local_vt, ldvt, &
                          work, lwork, rwork, iwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (associated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gesdd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gesvd:f77_gesvd]].
!> See also: [[mfi_gesvd]], [[f77_gesvd]].
pure subroutine mfi_sgesvd(a, s, u, vt, ww, job, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out) :: s(:)
    real(REAL32),      intent(out), optional, target :: u(:,:), vt(:,:)
    real(REAL32), intent(out), optional, target :: ww(:)
    character, intent(in), optional :: job
    character :: local_job
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobu, jobvt
    integer   :: m, n, lda, ldu, ldvt, lwork, allocation_status, deallocation_status
    real(REAL32),      target  :: s_work(1), l_a2(1,1)
    real(REAL32),      pointer :: local_u(:,:), local_vt(:,:), work(:)
    if (present(job)) then
        local_job = job
    else
        local_job = 'N'
    end if
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    if (present(u)) then
        ldu = max(1,size(u,1))
    else
        ldu = 1
    end if
    if (present(vt)) then
        ldvt = max(1,size(vt,1))
    else
        ldvt = 1
    end if
    if (present(u)) then
        if (size(u,2) == m) then
            jobu = 'A'
        else
            jobu = 'S'
        end if
        local_u => u
    else
        if (local_job == 'u' .or. local_job == 'U') then
            jobu = 'O'
        else
            jobu = 'N'
        end if
        local_u => l_a2
    end if
    if (present(vt)) then
        if (size(vt,1) == n) then
            jobvt = 'A'
        else
            jobvt = 'S'
        end if
        local_vt => vt
    else
        if (local_job == 'v' .or. local_job == 'V') then
            jobvt = 'O'
        else
            jobvt = 'N'
        end if
        local_vt => l_a2
    end if
    allocation_status = 0
    lwork = -1
    call f77_gesvd(jobu,jobvt,m,n,a,lda,s,local_u,ldu,local_vt,ldvt,s_work,lwork,local_info)
    if (local_info /= 0) then
        goto 404
    end if
    lwork = int(s_work(1))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gesvd(jobu,jobvt,m,n,a,lda,s,local_u,ldu,local_vt,ldvt,work,lwork,local_info)
    else
        local_info = -1000
    end if

    if (present(ww)) then
        ww = real(work(2:min(m,n)-1))
    end if
    deallocate(work, stat=deallocation_status)
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gesvd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gesvd:f77_gesvd]].
!> See also: [[mfi_gesvd]], [[f77_gesvd]].
pure subroutine mfi_dgesvd(a, s, u, vt, ww, job, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out) :: s(:)
    real(REAL64),      intent(out), optional, target :: u(:,:), vt(:,:)
    real(REAL64), intent(out), optional, target :: ww(:)
    character, intent(in), optional :: job
    character :: local_job
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobu, jobvt
    integer   :: m, n, lda, ldu, ldvt, lwork, allocation_status, deallocation_status
    real(REAL64),      target  :: s_work(1), l_a2(1,1)
    real(REAL64),      pointer :: local_u(:,:), local_vt(:,:), work(:)
    if (present(job)) then
        local_job = job
    else
        local_job = 'N'
    end if
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    if (present(u)) then
        ldu = max(1,size(u,1))
    else
        ldu = 1
    end if
    if (present(vt)) then
        ldvt = max(1,size(vt,1))
    else
        ldvt = 1
    end if
    if (present(u)) then
        if (size(u,2) == m) then
            jobu = 'A'
        else
            jobu = 'S'
        end if
        local_u => u
    else
        if (local_job == 'u' .or. local_job == 'U') then
            jobu = 'O'
        else
            jobu = 'N'
        end if
        local_u => l_a2
    end if
    if (present(vt)) then
        if (size(vt,1) == n) then
            jobvt = 'A'
        else
            jobvt = 'S'
        end if
        local_vt => vt
    else
        if (local_job == 'v' .or. local_job == 'V') then
            jobvt = 'O'
        else
            jobvt = 'N'
        end if
        local_vt => l_a2
    end if
    allocation_status = 0
    lwork = -1
    call f77_gesvd(jobu,jobvt,m,n,a,lda,s,local_u,ldu,local_vt,ldvt,s_work,lwork,local_info)
    if (local_info /= 0) then
        goto 404
    end if
    lwork = int(s_work(1))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gesvd(jobu,jobvt,m,n,a,lda,s,local_u,ldu,local_vt,ldvt,work,lwork,local_info)
    else
        local_info = -1000
    end if

    if (present(ww)) then
        ww = real(work(2:min(m,n)-1))
    end if
    deallocate(work, stat=deallocation_status)
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gesvd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gesvd:f77_gesvd]].
!> See also: [[mfi_gesvd]], [[f77_gesvd]].
pure subroutine mfi_cgesvd(a, s, u, vt, ww, job, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out) :: s(:)
    complex(REAL32),      intent(out), optional, target :: u(:,:), vt(:,:)
    real(REAL32), intent(out), optional, target :: ww(:)
    character, intent(in), optional :: job
    character :: local_job
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobu, jobvt
    integer   :: m, n, lda, ldu, ldvt, lwork, allocation_status, deallocation_status
    complex(REAL32),      target  :: s_work(1), l_a2(1,1)
    complex(REAL32),      pointer :: local_u(:,:), local_vt(:,:), work(:)
    real(REAL32), pointer :: rwork(:)
    if (present(job)) then
        local_job = job
    else
        local_job = 'N'
    end if
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    if (present(u)) then
        ldu = max(1,size(u,1))
    else
        ldu = 1
    end if
    if (present(vt)) then
        ldvt = max(1,size(vt,1))
    else
        ldvt = 1
    end if
    if (present(u)) then
        if (size(u,2) == m) then
            jobu = 'A'
        else
            jobu = 'S'
        end if
        local_u => u
    else
        if (local_job == 'u' .or. local_job == 'U') then
            jobu = 'O'
        else
            jobu = 'N'
        end if
        local_u => l_a2
    end if
    if (present(vt)) then
        if (size(vt,1) == n) then
            jobvt = 'A'
        else
            jobvt = 'S'
        end if
        local_vt => vt
    else
        if (local_job == 'v' .or. local_job == 'V') then
            jobvt = 'O'
        else
            jobvt = 'N'
        end if
        local_vt => l_a2
    end if
    allocation_status = 0
    lwork = -1
    allocate(rwork(5*min(m,n)), stat=allocation_status)
    call f77_gesvd(jobu,jobvt,m,n,a,lda,s,local_u,ldu,local_vt,ldvt,s_work,lwork,rwork,local_info)
    if (local_info /= 0) then
        goto 404
    end if
    lwork = int(s_work(1))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gesvd(jobu,jobvt,m,n,a,lda,s,local_u,ldu,local_vt,ldvt,work,lwork,rwork,local_info)
    else
        local_info = -1000
    end if

    if (present(ww)) then
        ww = real(work(2:min(m,n)-1))
    end if
    deallocate(work, stat=deallocation_status)
404 continue
    deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gesvd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gesvd:f77_gesvd]].
!> See also: [[mfi_gesvd]], [[f77_gesvd]].
pure subroutine mfi_zgesvd(a, s, u, vt, ww, job, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out) :: s(:)
    complex(REAL64),      intent(out), optional, target :: u(:,:), vt(:,:)
    real(REAL64), intent(out), optional, target :: ww(:)
    character, intent(in), optional :: job
    character :: local_job
    integer, intent(out), optional :: info
    integer :: local_info
    character :: jobu, jobvt
    integer   :: m, n, lda, ldu, ldvt, lwork, allocation_status, deallocation_status
    complex(REAL64),      target  :: s_work(1), l_a2(1,1)
    complex(REAL64),      pointer :: local_u(:,:), local_vt(:,:), work(:)
    real(REAL64), pointer :: rwork(:)
    if (present(job)) then
        local_job = job
    else
        local_job = 'N'
    end if
    lda = max(1,size(a,1))
    m = size(a,1)
    n = size(a,2)
    if (present(u)) then
        ldu = max(1,size(u,1))
    else
        ldu = 1
    end if
    if (present(vt)) then
        ldvt = max(1,size(vt,1))
    else
        ldvt = 1
    end if
    if (present(u)) then
        if (size(u,2) == m) then
            jobu = 'A'
        else
            jobu = 'S'
        end if
        local_u => u
    else
        if (local_job == 'u' .or. local_job == 'U') then
            jobu = 'O'
        else
            jobu = 'N'
        end if
        local_u => l_a2
    end if
    if (present(vt)) then
        if (size(vt,1) == n) then
            jobvt = 'A'
        else
            jobvt = 'S'
        end if
        local_vt => vt
    else
        if (local_job == 'v' .or. local_job == 'V') then
            jobvt = 'O'
        else
            jobvt = 'N'
        end if
        local_vt => l_a2
    end if
    allocation_status = 0
    lwork = -1
    allocate(rwork(5*min(m,n)), stat=allocation_status)
    call f77_gesvd(jobu,jobvt,m,n,a,lda,s,local_u,ldu,local_vt,ldvt,s_work,lwork,rwork,local_info)
    if (local_info /= 0) then
        goto 404
    end if
    lwork = int(s_work(1))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gesvd(jobu,jobvt,m,n,a,lda,s,local_u,ldu,local_vt,ldvt,work,lwork,rwork,local_info)
    else
        local_info = -1000
    end if

    if (present(ww)) then
        ww = real(work(2:min(m,n)-1))
    end if
    deallocate(work, stat=deallocation_status)
404 continue
    deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gesvd', local_info)
    end if
end subroutine
!> Modern interface for [[f77_orgqr:f77_orgqr]].
!> See also: [[mfi_orgqr]], [[f77_orgqr]].
!> Generates the real orthogonal matrix Q of the QR factorization
pure subroutine mfi_sorgqr(a, tau, k, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(in) :: tau(:)
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    real(REAL32), target  :: s_work(1)
    real(REAL32), pointer :: work(:)
    work => null()
    if (present(k)) then
        local_k = k
    else
        local_k = size(tau)
    end if
    lda = max(1, size(a,1))
    m = size(a, 1)
    n = size(a, 2)

    ! Query workspace size
    lwork = -1
    call f77_orgqr(m, n, local_k, a, lda, tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_orgqr(m, n, local_k, a, lda, tau, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_orgqr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_orgqr:f77_orgqr]].
!> See also: [[mfi_orgqr]], [[f77_orgqr]].
!> Generates the real orthogonal matrix Q of the QR factorization
pure subroutine mfi_dorgqr(a, tau, k, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(in) :: tau(:)
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    real(REAL64), target  :: s_work(1)
    real(REAL64), pointer :: work(:)
    work => null()
    if (present(k)) then
        local_k = k
    else
        local_k = size(tau)
    end if
    lda = max(1, size(a,1))
    m = size(a, 1)
    n = size(a, 2)

    ! Query workspace size
    lwork = -1
    call f77_orgqr(m, n, local_k, a, lda, tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_orgqr(m, n, local_k, a, lda, tau, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_orgqr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_orglq:f77_orglq]].
!> See also: [[mfi_orglq]], [[f77_orglq]].
!> Generates the real orthogonal matrix Q of the QR factorization
pure subroutine mfi_sorglq(a, tau, k, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(in) :: tau(:)
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    real(REAL32), target  :: s_work(1)
    real(REAL32), pointer :: work(:)
    work => null()
    if (present(k)) then
        local_k = k
    else
        local_k = size(tau)
    end if
    lda = max(1, size(a,1))
    m = size(a, 1)
    n = size(a, 2)

    ! Query workspace size
    lwork = -1
    call f77_orglq(m, n, local_k, a, lda, tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_orglq(m, n, local_k, a, lda, tau, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_orglq', local_info)
    end if
end subroutine
!> Modern interface for [[f77_orglq:f77_orglq]].
!> See also: [[mfi_orglq]], [[f77_orglq]].
!> Generates the real orthogonal matrix Q of the QR factorization
pure subroutine mfi_dorglq(a, tau, k, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(in) :: tau(:)
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    real(REAL64), target  :: s_work(1)
    real(REAL64), pointer :: work(:)
    work => null()
    if (present(k)) then
        local_k = k
    else
        local_k = size(tau)
    end if
    lda = max(1, size(a,1))
    m = size(a, 1)
    n = size(a, 2)

    ! Query workspace size
    lwork = -1
    call f77_orglq(m, n, local_k, a, lda, tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_orglq(m, n, local_k, a, lda, tau, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_orglq', local_info)
    end if
end subroutine
!> Modern interface for [[f77_orgql:f77_orgql]].
!> See also: [[mfi_orgql]], [[f77_orgql]].
!> Generates the real orthogonal matrix Q of the QR factorization
pure subroutine mfi_sorgql(a, tau, k, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(in) :: tau(:)
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    real(REAL32), target  :: s_work(1)
    real(REAL32), pointer :: work(:)
    work => null()
    if (present(k)) then
        local_k = k
    else
        local_k = size(tau)
    end if
    lda = max(1, size(a,1))
    m = size(a, 1)
    n = size(a, 2)

    ! Query workspace size
    lwork = -1
    call f77_orgql(m, n, local_k, a, lda, tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_orgql(m, n, local_k, a, lda, tau, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_orgql', local_info)
    end if
end subroutine
!> Modern interface for [[f77_orgql:f77_orgql]].
!> See also: [[mfi_orgql]], [[f77_orgql]].
!> Generates the real orthogonal matrix Q of the QR factorization
pure subroutine mfi_dorgql(a, tau, k, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(in) :: tau(:)
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    real(REAL64), target  :: s_work(1)
    real(REAL64), pointer :: work(:)
    work => null()
    if (present(k)) then
        local_k = k
    else
        local_k = size(tau)
    end if
    lda = max(1, size(a,1))
    m = size(a, 1)
    n = size(a, 2)

    ! Query workspace size
    lwork = -1
    call f77_orgql(m, n, local_k, a, lda, tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_orgql(m, n, local_k, a, lda, tau, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_orgql', local_info)
    end if
end subroutine
!> Modern interface for [[f77_orgrq:f77_orgrq]].
!> See also: [[mfi_orgrq]], [[f77_orgrq]].
!> Generates the real orthogonal matrix Q of the QR factorization
pure subroutine mfi_sorgrq(a, tau, k, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(in) :: tau(:)
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    real(REAL32), target  :: s_work(1)
    real(REAL32), pointer :: work(:)
    work => null()
    if (present(k)) then
        local_k = k
    else
        local_k = size(tau)
    end if
    lda = max(1, size(a,1))
    m = size(a, 1)
    n = size(a, 2)

    ! Query workspace size
    lwork = -1
    call f77_orgrq(m, n, local_k, a, lda, tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_orgrq(m, n, local_k, a, lda, tau, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_orgrq', local_info)
    end if
end subroutine
!> Modern interface for [[f77_orgrq:f77_orgrq]].
!> See also: [[mfi_orgrq]], [[f77_orgrq]].
!> Generates the real orthogonal matrix Q of the QR factorization
pure subroutine mfi_dorgrq(a, tau, k, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(in) :: tau(:)
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    real(REAL64), target  :: s_work(1)
    real(REAL64), pointer :: work(:)
    work => null()
    if (present(k)) then
        local_k = k
    else
        local_k = size(tau)
    end if
    lda = max(1, size(a,1))
    m = size(a, 1)
    n = size(a, 2)

    ! Query workspace size
    lwork = -1
    call f77_orgrq(m, n, local_k, a, lda, tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_orgrq(m, n, local_k, a, lda, tau, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_orgrq', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ungqr:f77_ungqr]].
!> See also: [[mfi_ungqr]], [[f77_ungqr]].
!> Generates the real orthogonal matrix Q of the QR factorization
pure subroutine mfi_cungqr(a, tau, k, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(in) :: tau(:)
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    complex(REAL32), target  :: s_work(1)
    complex(REAL32), pointer :: work(:)
    work => null()
    if (present(k)) then
        local_k = k
    else
        local_k = size(tau)
    end if
    lda = max(1, size(a,1))
    m = size(a, 1)
    n = size(a, 2)

    ! Query workspace size
    lwork = -1
    call f77_ungqr(m, n, local_k, a, lda, tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ungqr(m, n, local_k, a, lda, tau, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ungqr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ungqr:f77_ungqr]].
!> See also: [[mfi_ungqr]], [[f77_ungqr]].
!> Generates the real orthogonal matrix Q of the QR factorization
pure subroutine mfi_zungqr(a, tau, k, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(in) :: tau(:)
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    complex(REAL64), target  :: s_work(1)
    complex(REAL64), pointer :: work(:)
    work => null()
    if (present(k)) then
        local_k = k
    else
        local_k = size(tau)
    end if
    lda = max(1, size(a,1))
    m = size(a, 1)
    n = size(a, 2)

    ! Query workspace size
    lwork = -1
    call f77_ungqr(m, n, local_k, a, lda, tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ungqr(m, n, local_k, a, lda, tau, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ungqr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_unglq:f77_unglq]].
!> See also: [[mfi_unglq]], [[f77_unglq]].
!> Generates the real orthogonal matrix Q of the QR factorization
pure subroutine mfi_cunglq(a, tau, k, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(in) :: tau(:)
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    complex(REAL32), target  :: s_work(1)
    complex(REAL32), pointer :: work(:)
    work => null()
    if (present(k)) then
        local_k = k
    else
        local_k = size(tau)
    end if
    lda = max(1, size(a,1))
    m = size(a, 1)
    n = size(a, 2)

    ! Query workspace size
    lwork = -1
    call f77_unglq(m, n, local_k, a, lda, tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_unglq(m, n, local_k, a, lda, tau, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_unglq', local_info)
    end if
end subroutine
!> Modern interface for [[f77_unglq:f77_unglq]].
!> See also: [[mfi_unglq]], [[f77_unglq]].
!> Generates the real orthogonal matrix Q of the QR factorization
pure subroutine mfi_zunglq(a, tau, k, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(in) :: tau(:)
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    complex(REAL64), target  :: s_work(1)
    complex(REAL64), pointer :: work(:)
    work => null()
    if (present(k)) then
        local_k = k
    else
        local_k = size(tau)
    end if
    lda = max(1, size(a,1))
    m = size(a, 1)
    n = size(a, 2)

    ! Query workspace size
    lwork = -1
    call f77_unglq(m, n, local_k, a, lda, tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_unglq(m, n, local_k, a, lda, tau, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_unglq', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ungql:f77_ungql]].
!> See also: [[mfi_ungql]], [[f77_ungql]].
!> Generates the real orthogonal matrix Q of the QR factorization
pure subroutine mfi_cungql(a, tau, k, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(in) :: tau(:)
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    complex(REAL32), target  :: s_work(1)
    complex(REAL32), pointer :: work(:)
    work => null()
    if (present(k)) then
        local_k = k
    else
        local_k = size(tau)
    end if
    lda = max(1, size(a,1))
    m = size(a, 1)
    n = size(a, 2)

    ! Query workspace size
    lwork = -1
    call f77_ungql(m, n, local_k, a, lda, tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ungql(m, n, local_k, a, lda, tau, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ungql', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ungql:f77_ungql]].
!> See also: [[mfi_ungql]], [[f77_ungql]].
!> Generates the real orthogonal matrix Q of the QR factorization
pure subroutine mfi_zungql(a, tau, k, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(in) :: tau(:)
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    complex(REAL64), target  :: s_work(1)
    complex(REAL64), pointer :: work(:)
    work => null()
    if (present(k)) then
        local_k = k
    else
        local_k = size(tau)
    end if
    lda = max(1, size(a,1))
    m = size(a, 1)
    n = size(a, 2)

    ! Query workspace size
    lwork = -1
    call f77_ungql(m, n, local_k, a, lda, tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ungql(m, n, local_k, a, lda, tau, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ungql', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ungrq:f77_ungrq]].
!> See also: [[mfi_ungrq]], [[f77_ungrq]].
!> Generates the real orthogonal matrix Q of the QR factorization
pure subroutine mfi_cungrq(a, tau, k, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(in) :: tau(:)
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    complex(REAL32), target  :: s_work(1)
    complex(REAL32), pointer :: work(:)
    work => null()
    if (present(k)) then
        local_k = k
    else
        local_k = size(tau)
    end if
    lda = max(1, size(a,1))
    m = size(a, 1)
    n = size(a, 2)

    ! Query workspace size
    lwork = -1
    call f77_ungrq(m, n, local_k, a, lda, tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ungrq(m, n, local_k, a, lda, tau, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ungrq', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ungrq:f77_ungrq]].
!> See also: [[mfi_ungrq]], [[f77_ungrq]].
!> Generates the real orthogonal matrix Q of the QR factorization
pure subroutine mfi_zungrq(a, tau, k, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(in) :: tau(:)
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda, lwork, allocation_status, deallocation_status
    complex(REAL64), target  :: s_work(1)
    complex(REAL64), pointer :: work(:)
    work => null()
    if (present(k)) then
        local_k = k
    else
        local_k = size(tau)
    end if
    lda = max(1, size(a,1))
    m = size(a, 1)
    n = size(a, 2)

    ! Query workspace size
    lwork = -1
    call f77_ungrq(m, n, local_k, a, lda, tau, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ungrq(m, n, local_k, a, lda, tau, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ungrq', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ormqr:f77_ormqr]].
!> See also: [[mfi_ormqr]], [[f77_ormqr]].
!> Multiplies a matrix by the orthogonal matrix Q from geqrf
pure subroutine mfi_sormqr(a, tau, c, side, trans, info)
    integer, parameter :: wp = REAL32
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(in) :: tau(:)
    real(REAL32), intent(inout) :: c(:,:)
    integer :: m, n, k, lda, ldc, lwork, allocation_status, deallocation_status
    real(REAL32), target  :: s_work(1)
    real(REAL32), pointer :: work(:)
    work => null()
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1, size(a, 1))
    ldc = max(1, size(c, 1))
    m = size(c, 1)
    n = size(c, 2)
    k = size(tau)

    ! Query workspace size
    lwork = -1
    call f77_ormqr(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ormqr(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ormqr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ormqr:f77_ormqr]].
!> See also: [[mfi_ormqr]], [[f77_ormqr]].
!> Multiplies a matrix by the orthogonal matrix Q from geqrf
pure subroutine mfi_dormqr(a, tau, c, side, trans, info)
    integer, parameter :: wp = REAL64
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(in) :: tau(:)
    real(REAL64), intent(inout) :: c(:,:)
    integer :: m, n, k, lda, ldc, lwork, allocation_status, deallocation_status
    real(REAL64), target  :: s_work(1)
    real(REAL64), pointer :: work(:)
    work => null()
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1, size(a, 1))
    ldc = max(1, size(c, 1))
    m = size(c, 1)
    n = size(c, 2)
    k = size(tau)

    ! Query workspace size
    lwork = -1
    call f77_ormqr(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ormqr(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ormqr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ormrq:f77_ormrq]].
!> See also: [[mfi_ormrq]], [[f77_ormrq]].
!> Multiplies a matrix by the orthogonal matrix Q from geqrf
pure subroutine mfi_sormrq(a, tau, c, side, trans, info)
    integer, parameter :: wp = REAL32
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(in) :: tau(:)
    real(REAL32), intent(inout) :: c(:,:)
    integer :: m, n, k, lda, ldc, lwork, allocation_status, deallocation_status
    real(REAL32), target  :: s_work(1)
    real(REAL32), pointer :: work(:)
    work => null()
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1, size(a, 1))
    ldc = max(1, size(c, 1))
    m = size(c, 1)
    n = size(c, 2)
    k = size(tau)

    ! Query workspace size
    lwork = -1
    call f77_ormrq(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ormrq(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ormrq', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ormrq:f77_ormrq]].
!> See also: [[mfi_ormrq]], [[f77_ormrq]].
!> Multiplies a matrix by the orthogonal matrix Q from geqrf
pure subroutine mfi_dormrq(a, tau, c, side, trans, info)
    integer, parameter :: wp = REAL64
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(in) :: tau(:)
    real(REAL64), intent(inout) :: c(:,:)
    integer :: m, n, k, lda, ldc, lwork, allocation_status, deallocation_status
    real(REAL64), target  :: s_work(1)
    real(REAL64), pointer :: work(:)
    work => null()
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1, size(a, 1))
    ldc = max(1, size(c, 1))
    m = size(c, 1)
    n = size(c, 2)
    k = size(tau)

    ! Query workspace size
    lwork = -1
    call f77_ormrq(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_ormrq(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ormrq', local_info)
    end if
end subroutine
!> Modern interface for [[f77_unmqr:f77_unmqr]].
!> See also: [[mfi_unmqr]], [[f77_unmqr]].
!> Multiplies a matrix by the orthogonal matrix Q from geqrf
pure subroutine mfi_cunmqr(a, tau, c, side, trans, info)
    integer, parameter :: wp = REAL32
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(in) :: tau(:)
    complex(REAL32), intent(inout) :: c(:,:)
    integer :: m, n, k, lda, ldc, lwork, allocation_status, deallocation_status
    complex(REAL32), target  :: s_work(1)
    complex(REAL32), pointer :: work(:)
    work => null()
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1, size(a, 1))
    ldc = max(1, size(c, 1))
    m = size(c, 1)
    n = size(c, 2)
    k = size(tau)

    ! Query workspace size
    lwork = -1
    call f77_unmqr(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_unmqr(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_unmqr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_unmqr:f77_unmqr]].
!> See also: [[mfi_unmqr]], [[f77_unmqr]].
!> Multiplies a matrix by the orthogonal matrix Q from geqrf
pure subroutine mfi_zunmqr(a, tau, c, side, trans, info)
    integer, parameter :: wp = REAL64
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(in) :: tau(:)
    complex(REAL64), intent(inout) :: c(:,:)
    integer :: m, n, k, lda, ldc, lwork, allocation_status, deallocation_status
    complex(REAL64), target  :: s_work(1)
    complex(REAL64), pointer :: work(:)
    work => null()
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1, size(a, 1))
    ldc = max(1, size(c, 1))
    m = size(c, 1)
    n = size(c, 2)
    k = size(tau)

    ! Query workspace size
    lwork = -1
    call f77_unmqr(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_unmqr(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_unmqr', local_info)
    end if
end subroutine
!> Modern interface for [[f77_unmrq:f77_unmrq]].
!> See also: [[mfi_unmrq]], [[f77_unmrq]].
!> Multiplies a matrix by the orthogonal matrix Q from geqrf
pure subroutine mfi_cunmrq(a, tau, c, side, trans, info)
    integer, parameter :: wp = REAL32
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(in) :: tau(:)
    complex(REAL32), intent(inout) :: c(:,:)
    integer :: m, n, k, lda, ldc, lwork, allocation_status, deallocation_status
    complex(REAL32), target  :: s_work(1)
    complex(REAL32), pointer :: work(:)
    work => null()
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1, size(a, 1))
    ldc = max(1, size(c, 1))
    m = size(c, 1)
    n = size(c, 2)
    k = size(tau)

    ! Query workspace size
    lwork = -1
    call f77_unmrq(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_unmrq(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_unmrq', local_info)
    end if
end subroutine
!> Modern interface for [[f77_unmrq:f77_unmrq]].
!> See also: [[mfi_unmrq]], [[f77_unmrq]].
!> Multiplies a matrix by the orthogonal matrix Q from geqrf
pure subroutine mfi_zunmrq(a, tau, c, side, trans, info)
    integer, parameter :: wp = REAL64
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(in) :: tau(:)
    complex(REAL64), intent(inout) :: c(:,:)
    integer :: m, n, k, lda, ldc, lwork, allocation_status, deallocation_status
    complex(REAL64), target  :: s_work(1)
    complex(REAL64), pointer :: work(:)
    work => null()
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1, size(a, 1))
    ldc = max(1, size(c, 1))
    m = size(c, 1)
    n = size(c, 2)
    k = size(tau)

    ! Query workspace size
    lwork = -1
    call f77_unmrq(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_unmrq(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_unmrq', local_info)
    end if
end subroutine
!> Modern interface for [[f77_org2r:f77_org2r]].
!> See also: [[mfi_org2r]], [[f77_org2r]].
!> Generates the real orthogonal matrix Q of the QR factorization formed by geqr2
pure subroutine mfi_sorg2r(a, tau, k, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(in) :: tau(:)
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda
    real(REAL32), allocatable :: work(:)
    if (present(k)) then
        local_k = k
    else
        local_k = size(tau,1)
    end if
    lda = max(1, size(a,1))
    m = size(a, 1)
    n = size(a, 2)
    local_k = min(local_k, min(m, n))

    allocate(work(m)) ! Allocate workspace for generation
    call f77_org2r(m, n, local_k, a, lda, tau, work, local_info)
    deallocate(work)

    ! Error handling
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_org2r', local_info)
    end if
end subroutine
!> Modern interface for [[f77_org2r:f77_org2r]].
!> See also: [[mfi_org2r]], [[f77_org2r]].
!> Generates the real orthogonal matrix Q of the QR factorization formed by geqr2
pure subroutine mfi_dorg2r(a, tau, k, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(in) :: tau(:)
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda
    real(REAL64), allocatable :: work(:)
    if (present(k)) then
        local_k = k
    else
        local_k = size(tau,1)
    end if
    lda = max(1, size(a,1))
    m = size(a, 1)
    n = size(a, 2)
    local_k = min(local_k, min(m, n))

    allocate(work(m)) ! Allocate workspace for generation
    call f77_org2r(m, n, local_k, a, lda, tau, work, local_info)
    deallocate(work)

    ! Error handling
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_org2r', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ung2r:f77_ung2r]].
!> See also: [[mfi_ung2r]], [[f77_ung2r]].
!> Generates the real orthogonal matrix Q of the QR factorization formed by geqr2
pure subroutine mfi_cung2r(a, tau, k, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(in) :: tau(:)
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda
    complex(REAL32), allocatable :: work(:)
    if (present(k)) then
        local_k = k
    else
        local_k = size(tau,1)
    end if
    lda = max(1, size(a,1))
    m = size(a, 1)
    n = size(a, 2)
    local_k = min(local_k, min(m, n))

    allocate(work(m)) ! Allocate workspace for generation
    call f77_ung2r(m, n, local_k, a, lda, tau, work, local_info)
    deallocate(work)

    ! Error handling
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ung2r', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ung2r:f77_ung2r]].
!> See also: [[mfi_ung2r]], [[f77_ung2r]].
!> Generates the real orthogonal matrix Q of the QR factorization formed by geqr2
pure subroutine mfi_zung2r(a, tau, k, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(in) :: tau(:)
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda
    complex(REAL64), allocatable :: work(:)
    if (present(k)) then
        local_k = k
    else
        local_k = size(tau,1)
    end if
    lda = max(1, size(a,1))
    m = size(a, 1)
    n = size(a, 2)
    local_k = min(local_k, min(m, n))

    allocate(work(m)) ! Allocate workspace for generation
    call f77_ung2r(m, n, local_k, a, lda, tau, work, local_info)
    deallocate(work)

    ! Error handling
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ung2r', local_info)
    end if
end subroutine
!> Modern interface for [[f77_orm2r:f77_orm2r]].
!> See also: [[mfi_orm2r]], [[f77_orm2r]].
!> Multiplies a real matrix by the orthogonal matrix Q formed by geqr2
pure subroutine mfi_sorm2r(a, tau, c, side, trans, info)
    integer, parameter :: wp = REAL32
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(in) :: tau(:)
    real(REAL32), intent(inout) :: c(:,:)
    integer :: m, n, k, lda, ldc
    real(REAL32), allocatable :: work(:)
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1, size(a, 1))
    ldc = max(1, size(c, 1))
    m = size(c, 1)
    n = size(c, 2)

    if (local_side == 'L' .or. local_side == 'l') then
        k = size(tau, 1)
    else
        k = size(tau, 1)
    end if

    allocate(work(m*n)) ! Allocate sufficient workspace
    call f77_orm2r(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, work, local_info)
    deallocate(work)

    ! Error handling
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_orm2r', local_info)
    end if
end subroutine
!> Modern interface for [[f77_orm2r:f77_orm2r]].
!> See also: [[mfi_orm2r]], [[f77_orm2r]].
!> Multiplies a real matrix by the orthogonal matrix Q formed by geqr2
pure subroutine mfi_dorm2r(a, tau, c, side, trans, info)
    integer, parameter :: wp = REAL64
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(in) :: tau(:)
    real(REAL64), intent(inout) :: c(:,:)
    integer :: m, n, k, lda, ldc
    real(REAL64), allocatable :: work(:)
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1, size(a, 1))
    ldc = max(1, size(c, 1))
    m = size(c, 1)
    n = size(c, 2)

    if (local_side == 'L' .or. local_side == 'l') then
        k = size(tau, 1)
    else
        k = size(tau, 1)
    end if

    allocate(work(m*n)) ! Allocate sufficient workspace
    call f77_orm2r(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, work, local_info)
    deallocate(work)

    ! Error handling
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_orm2r', local_info)
    end if
end subroutine
!> Modern interface for [[f77_unm2r:f77_unm2r]].
!> See also: [[mfi_unm2r]], [[f77_unm2r]].
!> Multiplies a real matrix by the orthogonal matrix Q formed by geqr2
pure subroutine mfi_cunm2r(a, tau, c, side, trans, info)
    integer, parameter :: wp = REAL32
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(in) :: tau(:)
    complex(REAL32), intent(inout) :: c(:,:)
    integer :: m, n, k, lda, ldc
    complex(REAL32), allocatable :: work(:)
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1, size(a, 1))
    ldc = max(1, size(c, 1))
    m = size(c, 1)
    n = size(c, 2)

    if (local_side == 'L' .or. local_side == 'l') then
        k = size(tau, 1)
    else
        k = size(tau, 1)
    end if

    allocate(work(m*n)) ! Allocate sufficient workspace
    call f77_unm2r(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, work, local_info)
    deallocate(work)

    ! Error handling
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_unm2r', local_info)
    end if
end subroutine
!> Modern interface for [[f77_unm2r:f77_unm2r]].
!> See also: [[mfi_unm2r]], [[f77_unm2r]].
!> Multiplies a real matrix by the orthogonal matrix Q formed by geqr2
pure subroutine mfi_zunm2r(a, tau, c, side, trans, info)
    integer, parameter :: wp = REAL64
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(in) :: tau(:)
    complex(REAL64), intent(inout) :: c(:,:)
    integer :: m, n, k, lda, ldc
    complex(REAL64), allocatable :: work(:)
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1, size(a, 1))
    ldc = max(1, size(c, 1))
    m = size(c, 1)
    n = size(c, 2)

    if (local_side == 'L' .or. local_side == 'l') then
        k = size(tau, 1)
    else
        k = size(tau, 1)
    end if

    allocate(work(m*n)) ! Allocate sufficient workspace
    call f77_unm2r(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, work, local_info)
    deallocate(work)

    ! Error handling
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_unm2r', local_info)
    end if
end subroutine
!> Modern interface for [[f77_orgr2:f77_orgr2]].
!> See also: [[mfi_orgr2]], [[f77_orgr2]].
!> Generates the real orthogonal matrix Q of the RQ factorization formed by gerq2
pure subroutine mfi_sorgr2(a, tau, k, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(in) :: tau(:)
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda
    real(REAL32), allocatable :: work(:)
    if (present(k)) then
        local_k = k
    else
        local_k = size(tau,1)
    end if
    lda = max(1, size(a,1))
    m = size(a, 1)
    n = size(a, 2)
    local_k = min(local_k, min(m, n))

    allocate(work(m)) ! Allocate workspace for generation
    call f77_orgr2(m, n, local_k, a, lda, tau, work, local_info)
    deallocate(work)

    ! Error handling
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_orgr2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_orgr2:f77_orgr2]].
!> See also: [[mfi_orgr2]], [[f77_orgr2]].
!> Generates the real orthogonal matrix Q of the RQ factorization formed by gerq2
pure subroutine mfi_dorgr2(a, tau, k, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(in) :: tau(:)
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda
    real(REAL64), allocatable :: work(:)
    if (present(k)) then
        local_k = k
    else
        local_k = size(tau,1)
    end if
    lda = max(1, size(a,1))
    m = size(a, 1)
    n = size(a, 2)
    local_k = min(local_k, min(m, n))

    allocate(work(m)) ! Allocate workspace for generation
    call f77_orgr2(m, n, local_k, a, lda, tau, work, local_info)
    deallocate(work)

    ! Error handling
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_orgr2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ungr2:f77_ungr2]].
!> See also: [[mfi_ungr2]], [[f77_ungr2]].
!> Generates the real orthogonal matrix Q of the RQ factorization formed by gerq2
pure subroutine mfi_cungr2(a, tau, k, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(in) :: tau(:)
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda
    complex(REAL32), allocatable :: work(:)
    if (present(k)) then
        local_k = k
    else
        local_k = size(tau,1)
    end if
    lda = max(1, size(a,1))
    m = size(a, 1)
    n = size(a, 2)
    local_k = min(local_k, min(m, n))

    allocate(work(m)) ! Allocate workspace for generation
    call f77_ungr2(m, n, local_k, a, lda, tau, work, local_info)
    deallocate(work)

    ! Error handling
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ungr2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ungr2:f77_ungr2]].
!> See also: [[mfi_ungr2]], [[f77_ungr2]].
!> Generates the real orthogonal matrix Q of the RQ factorization formed by gerq2
pure subroutine mfi_zungr2(a, tau, k, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(in) :: tau(:)
    integer, intent(in), optional :: k
    integer :: local_k
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: m, n, lda
    complex(REAL64), allocatable :: work(:)
    if (present(k)) then
        local_k = k
    else
        local_k = size(tau,1)
    end if
    lda = max(1, size(a,1))
    m = size(a, 1)
    n = size(a, 2)
    local_k = min(local_k, min(m, n))

    allocate(work(m)) ! Allocate workspace for generation
    call f77_ungr2(m, n, local_k, a, lda, tau, work, local_info)
    deallocate(work)

    ! Error handling
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ungr2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ormr2:f77_ormr2]].
!> See also: [[mfi_ormr2]], [[f77_ormr2]].
!> Multiplies a real matrix by the orthogonal matrix Q formed by gerq2
pure subroutine mfi_sormr2(a, tau, c, side, trans, info)
    integer, parameter :: wp = REAL32
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(in) :: tau(:)
    real(REAL32), intent(inout) :: c(:,:)
    integer :: m, n, k, lda, ldc
    real(REAL32), allocatable :: work(:)
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1, size(a, 1))
    ldc = max(1, size(c, 1))
    m = size(c, 1)
    n = size(c, 2)

    if (local_side == 'L' .or. local_side == 'l') then
        k = size(tau, 1)
    else
        k = size(tau, 1)
    end if

    allocate(work(m*n)) ! Allocate sufficient workspace
    call f77_ormr2(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, work, local_info)
    deallocate(work)

    ! Error handling
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ormr2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ormr2:f77_ormr2]].
!> See also: [[mfi_ormr2]], [[f77_ormr2]].
!> Multiplies a real matrix by the orthogonal matrix Q formed by gerq2
pure subroutine mfi_dormr2(a, tau, c, side, trans, info)
    integer, parameter :: wp = REAL64
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(in) :: tau(:)
    real(REAL64), intent(inout) :: c(:,:)
    integer :: m, n, k, lda, ldc
    real(REAL64), allocatable :: work(:)
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1, size(a, 1))
    ldc = max(1, size(c, 1))
    m = size(c, 1)
    n = size(c, 2)

    if (local_side == 'L' .or. local_side == 'l') then
        k = size(tau, 1)
    else
        k = size(tau, 1)
    end if

    allocate(work(m*n)) ! Allocate sufficient workspace
    call f77_ormr2(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, work, local_info)
    deallocate(work)

    ! Error handling
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ormr2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_unmr2:f77_unmr2]].
!> See also: [[mfi_unmr2]], [[f77_unmr2]].
!> Multiplies a real matrix by the orthogonal matrix Q formed by gerq2
pure subroutine mfi_cunmr2(a, tau, c, side, trans, info)
    integer, parameter :: wp = REAL32
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(in) :: tau(:)
    complex(REAL32), intent(inout) :: c(:,:)
    integer :: m, n, k, lda, ldc
    complex(REAL32), allocatable :: work(:)
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1, size(a, 1))
    ldc = max(1, size(c, 1))
    m = size(c, 1)
    n = size(c, 2)

    if (local_side == 'L' .or. local_side == 'l') then
        k = size(tau, 1)
    else
        k = size(tau, 1)
    end if

    allocate(work(m*n)) ! Allocate sufficient workspace
    call f77_unmr2(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, work, local_info)
    deallocate(work)

    ! Error handling
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_unmr2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_unmr2:f77_unmr2]].
!> See also: [[mfi_unmr2]], [[f77_unmr2]].
!> Multiplies a real matrix by the orthogonal matrix Q formed by gerq2
pure subroutine mfi_zunmr2(a, tau, c, side, trans, info)
    integer, parameter :: wp = REAL64
    character, intent(in), optional :: side
    character :: local_side
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(in) :: tau(:)
    complex(REAL64), intent(inout) :: c(:,:)
    integer :: m, n, k, lda, ldc
    complex(REAL64), allocatable :: work(:)
    if (present(side)) then
        local_side = side
    else
        local_side = 'L'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    lda = max(1, size(a, 1))
    ldc = max(1, size(c, 1))
    m = size(c, 1)
    n = size(c, 2)

    if (local_side == 'L' .or. local_side == 'l') then
        k = size(tau, 1)
    else
        k = size(tau, 1)
    end if

    allocate(work(m*n)) ! Allocate sufficient workspace
    call f77_unmr2(local_side, local_trans, m, n, k, a, lda, tau, c, ldc, work, local_info)
    deallocate(work)

    ! Error handling
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_unmr2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_potrf:f77_potrf]].
!> See also: [[mfi_potrf]], [[f77_potrf]].
pure subroutine mfi_spotrf(a, info, uplo)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    call f77_potrf(local_uplo,n,a,lda,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_potrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_potrf:f77_potrf]].
!> See also: [[mfi_potrf]], [[f77_potrf]].
pure subroutine mfi_dpotrf(a, info, uplo)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    call f77_potrf(local_uplo,n,a,lda,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_potrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_potrf:f77_potrf]].
!> See also: [[mfi_potrf]], [[f77_potrf]].
pure subroutine mfi_cpotrf(a, info, uplo)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    call f77_potrf(local_uplo,n,a,lda,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_potrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_potrf:f77_potrf]].
!> See also: [[mfi_potrf]], [[f77_potrf]].
pure subroutine mfi_zpotrf(a, info, uplo)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    call f77_potrf(local_uplo,n,a,lda,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_potrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbtrf:f77_pbtrf]].
!> See also: [[mfi_pbtrf]], [[f77_pbtrf]].
!> Computes the Cholesky factorization \( A = U^H U \) (`uplo='U'`, the
!> default) or \( A = L L^H \) (`uplo='L'`) of a symmetric/Hermitian
!> positive definite band matrix.
!>
!> `ab` is the band matrix in LAPACK band storage, dimension `(kd+1, n)`;
!> the bandwidth `kd` is taken as `size(ab,1) - 1`. Only the triangle selected
!> by `uplo` is referenced.
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor of that
!> order is not positive definite); MFI's own errors are `-1001` (invalid
!> `uplo`, or an empty band array with `n > 0`).
pure subroutine mfi_spbtrf(ab, uplo, info)
    real(REAL32), intent(inout) :: ab(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab
    ldab = max(1,size(ab,1))
    kd = size(ab,1) - 1
    n = size(ab,2)
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0) then
        local_info = -1001
    else
        call f77_pbtrf(local_uplo, n, kd, ab, ldab, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbtrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbtrf:f77_pbtrf]].
!> See also: [[mfi_pbtrf]], [[f77_pbtrf]].
!> Computes the Cholesky factorization \( A = U^H U \) (`uplo='U'`, the
!> default) or \( A = L L^H \) (`uplo='L'`) of a symmetric/Hermitian
!> positive definite band matrix.
!>
!> `ab` is the band matrix in LAPACK band storage, dimension `(kd+1, n)`;
!> the bandwidth `kd` is taken as `size(ab,1) - 1`. Only the triangle selected
!> by `uplo` is referenced.
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor of that
!> order is not positive definite); MFI's own errors are `-1001` (invalid
!> `uplo`, or an empty band array with `n > 0`).
pure subroutine mfi_dpbtrf(ab, uplo, info)
    real(REAL64), intent(inout) :: ab(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab
    ldab = max(1,size(ab,1))
    kd = size(ab,1) - 1
    n = size(ab,2)
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0) then
        local_info = -1001
    else
        call f77_pbtrf(local_uplo, n, kd, ab, ldab, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbtrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbtrf:f77_pbtrf]].
!> See also: [[mfi_pbtrf]], [[f77_pbtrf]].
!> Computes the Cholesky factorization \( A = U^H U \) (`uplo='U'`, the
!> default) or \( A = L L^H \) (`uplo='L'`) of a symmetric/Hermitian
!> positive definite band matrix.
!>
!> `ab` is the band matrix in LAPACK band storage, dimension `(kd+1, n)`;
!> the bandwidth `kd` is taken as `size(ab,1) - 1`. Only the triangle selected
!> by `uplo` is referenced.
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor of that
!> order is not positive definite); MFI's own errors are `-1001` (invalid
!> `uplo`, or an empty band array with `n > 0`).
pure subroutine mfi_cpbtrf(ab, uplo, info)
    complex(REAL32), intent(inout) :: ab(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab
    ldab = max(1,size(ab,1))
    kd = size(ab,1) - 1
    n = size(ab,2)
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0) then
        local_info = -1001
    else
        call f77_pbtrf(local_uplo, n, kd, ab, ldab, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbtrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbtrf:f77_pbtrf]].
!> See also: [[mfi_pbtrf]], [[f77_pbtrf]].
!> Computes the Cholesky factorization \( A = U^H U \) (`uplo='U'`, the
!> default) or \( A = L L^H \) (`uplo='L'`) of a symmetric/Hermitian
!> positive definite band matrix.
!>
!> `ab` is the band matrix in LAPACK band storage, dimension `(kd+1, n)`;
!> the bandwidth `kd` is taken as `size(ab,1) - 1`. Only the triangle selected
!> by `uplo` is referenced.
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor of that
!> order is not positive definite); MFI's own errors are `-1001` (invalid
!> `uplo`, or an empty band array with `n > 0`).
pure subroutine mfi_zpbtrf(ab, uplo, info)
    complex(REAL64), intent(inout) :: ab(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab
    ldab = max(1,size(ab,1))
    kd = size(ab,1) - 1
    n = size(ab,2)
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0) then
        local_info = -1001
    else
        call f77_pbtrf(local_uplo, n, kd, ab, ldab, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbtrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbtrs:f77_pbtrs]].
!> See also: [[mfi_pbtrs]], [[f77_pbtrs]].
!> Solves the banded system \( A X = B \) using the Cholesky factors from
!> [[mfi_pbtrf]]. `ab` is the band storage `(kd+1, n)` of the factors.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid `uplo`, `b` with fewer than `n` rows, or an empty band with
!> `n > 0`).
pure subroutine mfi_spbtrs(ab, b, uplo, info)
    real(REAL32), intent(in) :: ab(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, nrhs, ldab, ldb
    n = size(ab,2)
    kd = size(ab,1) - 1
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0) then
        local_info = -1001
    else
        call f77_pbtrs(local_uplo, n, kd, nrhs, ab, ldab, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbtrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbtrs:f77_pbtrs]].
!> See also: [[mfi_pbtrs]], [[f77_pbtrs]].
!> Solves the banded system \( A X = B \) using the Cholesky factors from
!> [[mfi_pbtrf]]. `ab` is the band storage `(kd+1, n)` of the factors.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid `uplo`, `b` with fewer than `n` rows, or an empty band with
!> `n > 0`).
pure subroutine mfi_dpbtrs(ab, b, uplo, info)
    real(REAL64), intent(in) :: ab(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, nrhs, ldab, ldb
    n = size(ab,2)
    kd = size(ab,1) - 1
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0) then
        local_info = -1001
    else
        call f77_pbtrs(local_uplo, n, kd, nrhs, ab, ldab, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbtrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbtrs:f77_pbtrs]].
!> See also: [[mfi_pbtrs]], [[f77_pbtrs]].
!> Solves the banded system \( A X = B \) using the Cholesky factors from
!> [[mfi_pbtrf]]. `ab` is the band storage `(kd+1, n)` of the factors.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid `uplo`, `b` with fewer than `n` rows, or an empty band with
!> `n > 0`).
pure subroutine mfi_cpbtrs(ab, b, uplo, info)
    complex(REAL32), intent(in) :: ab(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, nrhs, ldab, ldb
    n = size(ab,2)
    kd = size(ab,1) - 1
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0) then
        local_info = -1001
    else
        call f77_pbtrs(local_uplo, n, kd, nrhs, ab, ldab, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbtrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbtrs:f77_pbtrs]].
!> See also: [[mfi_pbtrs]], [[f77_pbtrs]].
!> Solves the banded system \( A X = B \) using the Cholesky factors from
!> [[mfi_pbtrf]]. `ab` is the band storage `(kd+1, n)` of the factors.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid `uplo`, `b` with fewer than `n` rows, or an empty band with
!> `n > 0`).
pure subroutine mfi_zpbtrs(ab, b, uplo, info)
    complex(REAL64), intent(in) :: ab(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, nrhs, ldab, ldb
    n = size(ab,2)
    kd = size(ab,1) - 1
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0) then
        local_info = -1001
    else
        call f77_pbtrs(local_uplo, n, kd, nrhs, ab, ldab, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbtrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbsv:f77_pbsv]].
!> See also: [[mfi_pbsv]], [[f77_pbsv]].
!> Solves the positive definite banded system \( A X = B \). `ab` is the
!> band storage `(kd+1, n)` with `kd = size(ab,1)-1` and is overwritten
!> with the Cholesky factor.
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor is not
!> positive definite); MFI's own error is `-1001` (invalid `uplo`, or short
!> `ab`/`b`).
pure subroutine mfi_spbsv(ab, b, uplo, info)
    real(REAL32), intent(inout) :: ab(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, nrhs, ldab, ldb
    n = size(ab,2)
    kd = size(ab,1) - 1
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0 .or. size(b,1) < n) then
        local_info = -1001
    else
        call f77_pbsv(local_uplo, n, kd, nrhs, ab, ldab, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbsv:f77_pbsv]].
!> See also: [[mfi_pbsv]], [[f77_pbsv]].
!> Solves the positive definite banded system \( A X = B \). `ab` is the
!> band storage `(kd+1, n)` with `kd = size(ab,1)-1` and is overwritten
!> with the Cholesky factor.
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor is not
!> positive definite); MFI's own error is `-1001` (invalid `uplo`, or short
!> `ab`/`b`).
pure subroutine mfi_dpbsv(ab, b, uplo, info)
    real(REAL64), intent(inout) :: ab(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, nrhs, ldab, ldb
    n = size(ab,2)
    kd = size(ab,1) - 1
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0 .or. size(b,1) < n) then
        local_info = -1001
    else
        call f77_pbsv(local_uplo, n, kd, nrhs, ab, ldab, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbsv:f77_pbsv]].
!> See also: [[mfi_pbsv]], [[f77_pbsv]].
!> Solves the positive definite banded system \( A X = B \). `ab` is the
!> band storage `(kd+1, n)` with `kd = size(ab,1)-1` and is overwritten
!> with the Cholesky factor.
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor is not
!> positive definite); MFI's own error is `-1001` (invalid `uplo`, or short
!> `ab`/`b`).
pure subroutine mfi_cpbsv(ab, b, uplo, info)
    complex(REAL32), intent(inout) :: ab(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, nrhs, ldab, ldb
    n = size(ab,2)
    kd = size(ab,1) - 1
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0 .or. size(b,1) < n) then
        local_info = -1001
    else
        call f77_pbsv(local_uplo, n, kd, nrhs, ab, ldab, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pbsv:f77_pbsv]].
!> See also: [[mfi_pbsv]], [[f77_pbsv]].
!> Solves the positive definite banded system \( A X = B \). `ab` is the
!> band storage `(kd+1, n)` with `kd = size(ab,1)-1` and is overwritten
!> with the Cholesky factor.
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor is not
!> positive definite); MFI's own error is `-1001` (invalid `uplo`, or short
!> `ab`/`b`).
pure subroutine mfi_zpbsv(ab, b, uplo, info)
    complex(REAL64), intent(inout) :: ab(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, nrhs, ldab, ldb
    n = size(ab,2)
    kd = size(ab,1) - 1
    nrhs = size(b,2)
    ldab = max(1,size(ab,1))
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else if (kd < 0 .or. size(b,1) < n) then
        local_info = -1001
    else
        call f77_pbsv(local_uplo, n, kd, nrhs, ab, ldab, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pbsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbtrf:f77_gbtrf]].
!> See also: [[mfi_gbtrf]], [[f77_gbtrf]].
!> Computes the LU factorization of a general band matrix stored in band
!> form: `ab` has at least `2*kl+ku+1` rows and `n = size(ab,2)` columns.
!> On entry the matrix is stored with the diagonal in row `kl+ku+1`; the
!> first `kl` rows are scratch and are overwritten with the `U` factor,
!> while the multipliers fill the rows below.
!>
!> `m` defaults to `n`, `kl` to `(ldab-1)/3` and `ku` to `ldab-2*kl-1`
!> (LAPACK95-style inference), so a square band matrix with `kl == ku`
!> needs no extra arguments. `ipiv` (optional) receives the pivots.
!>
!> `info` follows the LAPACK convention (`> 0`: U(i,i) is exactly zero);
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (invalid
!> sizes or `ipiv` too short).
pure subroutine mfi_sgbtrf(ab, ipiv, m, kl, ku, info)
    real(REAL32), intent(inout) :: ab(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(in), optional :: m
    integer :: local_m
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: l_m, n, ldab, l_kl, l_ku, minmn, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    ldab = max(1,size(ab,1))
    n = size(ab,2)
    l_m = n
    if (present(m)) l_m = m
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    minmn = min(l_m, n)
    local_info = 0
    allocation_status = 0
    if (l_m < 0 .or. l_kl < 0 .or. l_ku < 0) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    if (size(ab,1) < 2*l_kl+l_ku+1) then
        local_info = -1001
        goto 404
    end if
    if (present(ipiv)) then
        if (size(ipiv) < minmn) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(minmn), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    call f77_gbtrf(l_m, n, l_kl, l_ku, ab, ldab, local_ipiv, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbtrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbtrf:f77_gbtrf]].
!> See also: [[mfi_gbtrf]], [[f77_gbtrf]].
!> Computes the LU factorization of a general band matrix stored in band
!> form: `ab` has at least `2*kl+ku+1` rows and `n = size(ab,2)` columns.
!> On entry the matrix is stored with the diagonal in row `kl+ku+1`; the
!> first `kl` rows are scratch and are overwritten with the `U` factor,
!> while the multipliers fill the rows below.
!>
!> `m` defaults to `n`, `kl` to `(ldab-1)/3` and `ku` to `ldab-2*kl-1`
!> (LAPACK95-style inference), so a square band matrix with `kl == ku`
!> needs no extra arguments. `ipiv` (optional) receives the pivots.
!>
!> `info` follows the LAPACK convention (`> 0`: U(i,i) is exactly zero);
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (invalid
!> sizes or `ipiv` too short).
pure subroutine mfi_dgbtrf(ab, ipiv, m, kl, ku, info)
    real(REAL64), intent(inout) :: ab(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(in), optional :: m
    integer :: local_m
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: l_m, n, ldab, l_kl, l_ku, minmn, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    ldab = max(1,size(ab,1))
    n = size(ab,2)
    l_m = n
    if (present(m)) l_m = m
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    minmn = min(l_m, n)
    local_info = 0
    allocation_status = 0
    if (l_m < 0 .or. l_kl < 0 .or. l_ku < 0) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    if (size(ab,1) < 2*l_kl+l_ku+1) then
        local_info = -1001
        goto 404
    end if
    if (present(ipiv)) then
        if (size(ipiv) < minmn) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(minmn), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    call f77_gbtrf(l_m, n, l_kl, l_ku, ab, ldab, local_ipiv, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbtrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbtrf:f77_gbtrf]].
!> See also: [[mfi_gbtrf]], [[f77_gbtrf]].
!> Computes the LU factorization of a general band matrix stored in band
!> form: `ab` has at least `2*kl+ku+1` rows and `n = size(ab,2)` columns.
!> On entry the matrix is stored with the diagonal in row `kl+ku+1`; the
!> first `kl` rows are scratch and are overwritten with the `U` factor,
!> while the multipliers fill the rows below.
!>
!> `m` defaults to `n`, `kl` to `(ldab-1)/3` and `ku` to `ldab-2*kl-1`
!> (LAPACK95-style inference), so a square band matrix with `kl == ku`
!> needs no extra arguments. `ipiv` (optional) receives the pivots.
!>
!> `info` follows the LAPACK convention (`> 0`: U(i,i) is exactly zero);
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (invalid
!> sizes or `ipiv` too short).
pure subroutine mfi_cgbtrf(ab, ipiv, m, kl, ku, info)
    complex(REAL32), intent(inout) :: ab(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(in), optional :: m
    integer :: local_m
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: l_m, n, ldab, l_kl, l_ku, minmn, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    ldab = max(1,size(ab,1))
    n = size(ab,2)
    l_m = n
    if (present(m)) l_m = m
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    minmn = min(l_m, n)
    local_info = 0
    allocation_status = 0
    if (l_m < 0 .or. l_kl < 0 .or. l_ku < 0) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    if (size(ab,1) < 2*l_kl+l_ku+1) then
        local_info = -1001
        goto 404
    end if
    if (present(ipiv)) then
        if (size(ipiv) < minmn) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(minmn), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    call f77_gbtrf(l_m, n, l_kl, l_ku, ab, ldab, local_ipiv, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbtrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbtrf:f77_gbtrf]].
!> See also: [[mfi_gbtrf]], [[f77_gbtrf]].
!> Computes the LU factorization of a general band matrix stored in band
!> form: `ab` has at least `2*kl+ku+1` rows and `n = size(ab,2)` columns.
!> On entry the matrix is stored with the diagonal in row `kl+ku+1`; the
!> first `kl` rows are scratch and are overwritten with the `U` factor,
!> while the multipliers fill the rows below.
!>
!> `m` defaults to `n`, `kl` to `(ldab-1)/3` and `ku` to `ldab-2*kl-1`
!> (LAPACK95-style inference), so a square band matrix with `kl == ku`
!> needs no extra arguments. `ipiv` (optional) receives the pivots.
!>
!> `info` follows the LAPACK convention (`> 0`: U(i,i) is exactly zero);
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (invalid
!> sizes or `ipiv` too short).
pure subroutine mfi_zgbtrf(ab, ipiv, m, kl, ku, info)
    complex(REAL64), intent(inout) :: ab(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(in), optional :: m
    integer :: local_m
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: l_m, n, ldab, l_kl, l_ku, minmn, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    ldab = max(1,size(ab,1))
    n = size(ab,2)
    l_m = n
    if (present(m)) l_m = m
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    minmn = min(l_m, n)
    local_info = 0
    allocation_status = 0
    if (l_m < 0 .or. l_kl < 0 .or. l_ku < 0) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    if (size(ab,1) < 2*l_kl+l_ku+1) then
        local_info = -1001
        goto 404
    end if
    if (present(ipiv)) then
        if (size(ipiv) < minmn) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(minmn), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    call f77_gbtrf(l_m, n, l_kl, l_ku, ab, ldab, local_ipiv, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbtrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbtrs:f77_gbtrs]].
!> See also: [[mfi_gbtrs]], [[f77_gbtrs]].
!> Solves \( A X = B \) (`trans='N'`, the default), \( A^T X = B \)
!> (`trans='T'`, or `'C'` for real types) or \( A^H X = B \) (`'C'` for
!> complex types) using the factors from [[mfi_gbtrf]].
!>
!> `kl` defaults to `(ldab-1)/3` and `ku` to `ldab-2*kl-1`, like
!> [[mfi_gbtrf]]; `n = size(ab,2)` and the system is assumed square.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid `trans`, `kl`/`ku`, or short `ab`/`ipiv`/`b`).
pure subroutine mfi_sgbtrs(ab, ipiv, b, trans, kl, ku, info)
    real(REAL32), intent(in) :: ab(:,:)
    integer, intent(in) :: ipiv(:)
    real(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab, l_kl, l_ku, nrhs, ldb
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    if (index('NnTtCc', local_trans) == 0 .or. l_kl < 0 .or. l_ku < 0 .or. &
        size(ab,1) < 2*l_kl+l_ku+1 .or. size(ipiv) < n .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_gbtrs(local_trans, n, l_kl, l_ku, nrhs, ab, ldab, ipiv, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbtrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbtrs:f77_gbtrs]].
!> See also: [[mfi_gbtrs]], [[f77_gbtrs]].
!> Solves \( A X = B \) (`trans='N'`, the default), \( A^T X = B \)
!> (`trans='T'`, or `'C'` for real types) or \( A^H X = B \) (`'C'` for
!> complex types) using the factors from [[mfi_gbtrf]].
!>
!> `kl` defaults to `(ldab-1)/3` and `ku` to `ldab-2*kl-1`, like
!> [[mfi_gbtrf]]; `n = size(ab,2)` and the system is assumed square.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid `trans`, `kl`/`ku`, or short `ab`/`ipiv`/`b`).
pure subroutine mfi_dgbtrs(ab, ipiv, b, trans, kl, ku, info)
    real(REAL64), intent(in) :: ab(:,:)
    integer, intent(in) :: ipiv(:)
    real(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab, l_kl, l_ku, nrhs, ldb
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    if (index('NnTtCc', local_trans) == 0 .or. l_kl < 0 .or. l_ku < 0 .or. &
        size(ab,1) < 2*l_kl+l_ku+1 .or. size(ipiv) < n .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_gbtrs(local_trans, n, l_kl, l_ku, nrhs, ab, ldab, ipiv, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbtrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbtrs:f77_gbtrs]].
!> See also: [[mfi_gbtrs]], [[f77_gbtrs]].
!> Solves \( A X = B \) (`trans='N'`, the default), \( A^T X = B \)
!> (`trans='T'`, or `'C'` for real types) or \( A^H X = B \) (`'C'` for
!> complex types) using the factors from [[mfi_gbtrf]].
!>
!> `kl` defaults to `(ldab-1)/3` and `ku` to `ldab-2*kl-1`, like
!> [[mfi_gbtrf]]; `n = size(ab,2)` and the system is assumed square.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid `trans`, `kl`/`ku`, or short `ab`/`ipiv`/`b`).
pure subroutine mfi_cgbtrs(ab, ipiv, b, trans, kl, ku, info)
    complex(REAL32), intent(in) :: ab(:,:)
    integer, intent(in) :: ipiv(:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab, l_kl, l_ku, nrhs, ldb
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    if (index('NnTtCc', local_trans) == 0 .or. l_kl < 0 .or. l_ku < 0 .or. &
        size(ab,1) < 2*l_kl+l_ku+1 .or. size(ipiv) < n .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_gbtrs(local_trans, n, l_kl, l_ku, nrhs, ab, ldab, ipiv, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbtrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbtrs:f77_gbtrs]].
!> See also: [[mfi_gbtrs]], [[f77_gbtrs]].
!> Solves \( A X = B \) (`trans='N'`, the default), \( A^T X = B \)
!> (`trans='T'`, or `'C'` for real types) or \( A^H X = B \) (`'C'` for
!> complex types) using the factors from [[mfi_gbtrf]].
!>
!> `kl` defaults to `(ldab-1)/3` and `ku` to `ldab-2*kl-1`, like
!> [[mfi_gbtrf]]; `n = size(ab,2)` and the system is assumed square.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (invalid `trans`, `kl`/`ku`, or short `ab`/`ipiv`/`b`).
pure subroutine mfi_zgbtrs(ab, ipiv, b, trans, kl, ku, info)
    complex(REAL64), intent(in) :: ab(:,:)
    integer, intent(in) :: ipiv(:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab, l_kl, l_ku, nrhs, ldb
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    if (index('NnTtCc', local_trans) == 0 .or. l_kl < 0 .or. l_ku < 0 .or. &
        size(ab,1) < 2*l_kl+l_ku+1 .or. size(ipiv) < n .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_gbtrs(local_trans, n, l_kl, l_ku, nrhs, ab, ldab, ipiv, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbtrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbsv:f77_gbsv]].
!> See also: [[mfi_gbsv]], [[f77_gbsv]].
!> Solves the general banded system \( A X = B \). `ab` is the band
!> storage with at least `2*kl+ku+1` rows and `n = size(ab,2)` columns;
!> `kl` defaults to `(ldab-1)/3` and `ku` to `ldab-2*kl-1` (as in
!> [[mfi_gbtrf]]). `ipiv` is optional.
!>
!> `info` follows the LAPACK convention (`> 0`: U(i,i) is exactly zero);
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (invalid
!> sizes or `ipiv`/`b` too short).
pure subroutine mfi_sgbsv(ab, ipiv, b, kl, ku, info)
    real(REAL32), intent(inout) :: ab(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab, l_kl, l_ku, nrhs, ldb, minmn, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    minmn = n
    local_info = 0
    allocation_status = 0
    if (l_kl < 0 .or. l_ku < 0 .or. l_kl > ldab-1 .or. l_ku > ldab-1) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    if (size(ab,1) < 2*l_kl+l_ku+1 .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(ipiv)) then
        if (size(ipiv) < minmn) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(minmn), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    call f77_gbsv(n, l_kl, l_ku, nrhs, ab, ldab, local_ipiv, b, ldb, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbsv:f77_gbsv]].
!> See also: [[mfi_gbsv]], [[f77_gbsv]].
!> Solves the general banded system \( A X = B \). `ab` is the band
!> storage with at least `2*kl+ku+1` rows and `n = size(ab,2)` columns;
!> `kl` defaults to `(ldab-1)/3` and `ku` to `ldab-2*kl-1` (as in
!> [[mfi_gbtrf]]). `ipiv` is optional.
!>
!> `info` follows the LAPACK convention (`> 0`: U(i,i) is exactly zero);
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (invalid
!> sizes or `ipiv`/`b` too short).
pure subroutine mfi_dgbsv(ab, ipiv, b, kl, ku, info)
    real(REAL64), intent(inout) :: ab(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab, l_kl, l_ku, nrhs, ldb, minmn, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    minmn = n
    local_info = 0
    allocation_status = 0
    if (l_kl < 0 .or. l_ku < 0 .or. l_kl > ldab-1 .or. l_ku > ldab-1) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    if (size(ab,1) < 2*l_kl+l_ku+1 .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(ipiv)) then
        if (size(ipiv) < minmn) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(minmn), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    call f77_gbsv(n, l_kl, l_ku, nrhs, ab, ldab, local_ipiv, b, ldb, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbsv:f77_gbsv]].
!> See also: [[mfi_gbsv]], [[f77_gbsv]].
!> Solves the general banded system \( A X = B \). `ab` is the band
!> storage with at least `2*kl+ku+1` rows and `n = size(ab,2)` columns;
!> `kl` defaults to `(ldab-1)/3` and `ku` to `ldab-2*kl-1` (as in
!> [[mfi_gbtrf]]). `ipiv` is optional.
!>
!> `info` follows the LAPACK convention (`> 0`: U(i,i) is exactly zero);
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (invalid
!> sizes or `ipiv`/`b` too short).
pure subroutine mfi_cgbsv(ab, ipiv, b, kl, ku, info)
    complex(REAL32), intent(inout) :: ab(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab, l_kl, l_ku, nrhs, ldb, minmn, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    minmn = n
    local_info = 0
    allocation_status = 0
    if (l_kl < 0 .or. l_ku < 0 .or. l_kl > ldab-1 .or. l_ku > ldab-1) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    if (size(ab,1) < 2*l_kl+l_ku+1 .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(ipiv)) then
        if (size(ipiv) < minmn) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(minmn), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    call f77_gbsv(n, l_kl, l_ku, nrhs, ab, ldab, local_ipiv, b, ldb, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gbsv:f77_gbsv]].
!> See also: [[mfi_gbsv]], [[f77_gbsv]].
!> Solves the general banded system \( A X = B \). `ab` is the band
!> storage with at least `2*kl+ku+1` rows and `n = size(ab,2)` columns;
!> `kl` defaults to `(ldab-1)/3` and `ku` to `ldab-2*kl-1` (as in
!> [[mfi_gbtrf]]). `ipiv` is optional.
!>
!> `info` follows the LAPACK convention (`> 0`: U(i,i) is exactly zero);
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (invalid
!> sizes or `ipiv`/`b` too short).
pure subroutine mfi_zgbsv(ab, ipiv, b, kl, ku, info)
    complex(REAL64), intent(inout) :: ab(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(in), optional :: kl
    integer :: local_kl
    integer, intent(in), optional :: ku
    integer :: local_ku
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldab, l_kl, l_ku, nrhs, ldb, minmn, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    n = size(ab,2)
    ldab = max(1,size(ab,1))
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    l_kl = (ldab-1)/3
    if (present(kl)) l_kl = kl
    l_ku = ldab-2*l_kl-1
    if (present(ku)) l_ku = ku
    minmn = n
    local_info = 0
    allocation_status = 0
    if (l_kl < 0 .or. l_ku < 0 .or. l_kl > ldab-1 .or. l_ku > ldab-1) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    if (size(ab,1) < 2*l_kl+l_ku+1 .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(ipiv)) then
        if (size(ipiv) < minmn) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(minmn), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    call f77_gbsv(n, l_kl, l_ku, nrhs, ab, ldab, local_ipiv, b, ldb, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gbsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_potf2:f77_potf2]].
!> See also: [[mfi_potf2]], [[f77_potf2]].
pure subroutine mfi_spotf2(a, info, uplo)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    call f77_potf2(local_uplo,n,a,lda,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_potf2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_potf2:f77_potf2]].
!> See also: [[mfi_potf2]], [[f77_potf2]].
pure subroutine mfi_dpotf2(a, info, uplo)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    call f77_potf2(local_uplo,n,a,lda,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_potf2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_potf2:f77_potf2]].
!> See also: [[mfi_potf2]], [[f77_potf2]].
pure subroutine mfi_cpotf2(a, info, uplo)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    call f77_potf2(local_uplo,n,a,lda,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_potf2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_potf2:f77_potf2]].
!> See also: [[mfi_potf2]], [[f77_potf2]].
pure subroutine mfi_zpotf2(a, info, uplo)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    call f77_potf2(local_uplo,n,a,lda,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_potf2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pstrf:f77_pstrf]].
!> See also: [[mfi_pstrf]], [[f77_pstrf]].
!> Computes the Cholesky factorization with complete pivoting of a
!> symmetric/Hermitian positive semidefinite matrix:
!> \( P^T A P = U^T U \) (`uplo='U'`) or \( P^T A P = L L^T \) (`uplo='L'`).
!> `rank` returns the rank and `piv` the permutation. `tol < 0` (default)
!> uses \( n \epsilon \max(A_{kk}) \).
!>
!> `info` follows the LAPACK convention: `> 0` means A is rank deficient
!> (with the computed rank) or not positive semidefinite; MFI's own errors
!> are `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_spstrf(a, piv, rank, tol, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    integer, intent(out), optional, target :: piv(:)
    integer, intent(out), optional :: rank
    integer :: local_rank
    real(REAL32), intent(in), optional :: tol
    real(REAL32) :: local_tol
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    integer, pointer :: local_piv(:)
    real(REAL32), allocatable :: work(:)
    local_piv => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    local_rank = 0
    if (present(piv)) then
        if (size(piv) < n) then
            local_info = -1001
            goto 404
        end if
        local_piv => piv
    else
        allocate(local_piv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(tol)) then
        local_tol = tol
    else
        local_tol = -1.0_wp
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_pstrf(local_uplo, n, a, lda, local_piv, local_rank, local_tol, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    ! LAPACK leaves RANK undefined for N == 0 or on argument errors
    if (n == 0 .or. local_info < 0) local_rank = 0
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(piv) .and. associated(local_piv)) &
        deallocate(local_piv, stat=deallocation_status)
    if (present(rank)) rank = local_rank
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pstrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pstrf:f77_pstrf]].
!> See also: [[mfi_pstrf]], [[f77_pstrf]].
!> Computes the Cholesky factorization with complete pivoting of a
!> symmetric/Hermitian positive semidefinite matrix:
!> \( P^T A P = U^T U \) (`uplo='U'`) or \( P^T A P = L L^T \) (`uplo='L'`).
!> `rank` returns the rank and `piv` the permutation. `tol < 0` (default)
!> uses \( n \epsilon \max(A_{kk}) \).
!>
!> `info` follows the LAPACK convention: `> 0` means A is rank deficient
!> (with the computed rank) or not positive semidefinite; MFI's own errors
!> are `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_dpstrf(a, piv, rank, tol, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    integer, intent(out), optional, target :: piv(:)
    integer, intent(out), optional :: rank
    integer :: local_rank
    real(REAL64), intent(in), optional :: tol
    real(REAL64) :: local_tol
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    integer, pointer :: local_piv(:)
    real(REAL64), allocatable :: work(:)
    local_piv => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    local_rank = 0
    if (present(piv)) then
        if (size(piv) < n) then
            local_info = -1001
            goto 404
        end if
        local_piv => piv
    else
        allocate(local_piv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(tol)) then
        local_tol = tol
    else
        local_tol = -1.0_wp
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_pstrf(local_uplo, n, a, lda, local_piv, local_rank, local_tol, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    ! LAPACK leaves RANK undefined for N == 0 or on argument errors
    if (n == 0 .or. local_info < 0) local_rank = 0
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(piv) .and. associated(local_piv)) &
        deallocate(local_piv, stat=deallocation_status)
    if (present(rank)) rank = local_rank
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pstrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pstrf:f77_pstrf]].
!> See also: [[mfi_pstrf]], [[f77_pstrf]].
!> Computes the Cholesky factorization with complete pivoting of a
!> symmetric/Hermitian positive semidefinite matrix:
!> \( P^T A P = U^T U \) (`uplo='U'`) or \( P^T A P = L L^T \) (`uplo='L'`).
!> `rank` returns the rank and `piv` the permutation. `tol < 0` (default)
!> uses \( n \epsilon \max(A_{kk}) \).
!>
!> `info` follows the LAPACK convention: `> 0` means A is rank deficient
!> (with the computed rank) or not positive semidefinite; MFI's own errors
!> are `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_cpstrf(a, piv, rank, tol, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    integer, intent(out), optional, target :: piv(:)
    integer, intent(out), optional :: rank
    integer :: local_rank
    real(REAL32), intent(in), optional :: tol
    real(REAL32) :: local_tol
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    integer, pointer :: local_piv(:)
    complex(REAL32), allocatable :: work(:)
    local_piv => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    local_rank = 0
    if (present(piv)) then
        if (size(piv) < n) then
            local_info = -1001
            goto 404
        end if
        local_piv => piv
    else
        allocate(local_piv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(tol)) then
        local_tol = tol
    else
        local_tol = -1.0_wp
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_pstrf(local_uplo, n, a, lda, local_piv, local_rank, local_tol, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    ! LAPACK leaves RANK undefined for N == 0 or on argument errors
    if (n == 0 .or. local_info < 0) local_rank = 0
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(piv) .and. associated(local_piv)) &
        deallocate(local_piv, stat=deallocation_status)
    if (present(rank)) rank = local_rank
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pstrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pstrf:f77_pstrf]].
!> See also: [[mfi_pstrf]], [[f77_pstrf]].
!> Computes the Cholesky factorization with complete pivoting of a
!> symmetric/Hermitian positive semidefinite matrix:
!> \( P^T A P = U^T U \) (`uplo='U'`) or \( P^T A P = L L^T \) (`uplo='L'`).
!> `rank` returns the rank and `piv` the permutation. `tol < 0` (default)
!> uses \( n \epsilon \max(A_{kk}) \).
!>
!> `info` follows the LAPACK convention: `> 0` means A is rank deficient
!> (with the computed rank) or not positive semidefinite; MFI's own errors
!> are `-1000` (allocation failure) and `-1001` (invalid wrapper argument).
pure subroutine mfi_zpstrf(a, piv, rank, tol, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    integer, intent(out), optional, target :: piv(:)
    integer, intent(out), optional :: rank
    integer :: local_rank
    real(REAL64), intent(in), optional :: tol
    real(REAL64) :: local_tol
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    integer, pointer :: local_piv(:)
    complex(REAL64), allocatable :: work(:)
    local_piv => null()
    n = size(a,2)
    lda = max(1,size(a,1))
    local_rank = 0
    if (present(piv)) then
        if (size(piv) < n) then
            local_info = -1001
            goto 404
        end if
        local_piv => piv
    else
        allocate(local_piv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(tol)) then
        local_tol = tol
    else
        local_tol = -1.0_wp
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_pstrf(local_uplo, n, a, lda, local_piv, local_rank, local_tol, work, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    ! LAPACK leaves RANK undefined for N == 0 or on argument errors
    if (n == 0 .or. local_info < 0) local_rank = 0
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(piv) .and. associated(local_piv)) &
        deallocate(local_piv, stat=deallocation_status)
    if (present(rank)) rank = local_rank
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pstrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_potri:f77_potri]].
!> See also: [[mfi_potri]], [[f77_potri]].
pure subroutine mfi_spotri(a, info, uplo)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    call f77_potri(local_uplo,n,a,lda,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_potri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_potri:f77_potri]].
!> See also: [[mfi_potri]], [[f77_potri]].
pure subroutine mfi_dpotri(a, info, uplo)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    call f77_potri(local_uplo,n,a,lda,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_potri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_potri:f77_potri]].
!> See also: [[mfi_potri]], [[f77_potri]].
pure subroutine mfi_cpotri(a, info, uplo)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    call f77_potri(local_uplo,n,a,lda,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_potri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_potri:f77_potri]].
!> See also: [[mfi_potri]], [[f77_potri]].
pure subroutine mfi_zpotri(a, info, uplo)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    call f77_potri(local_uplo,n,a,lda,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_potri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_potrs:f77_potrs]].
!> See also: [[mfi_potrs]], [[f77_potrs]].
pure subroutine mfi_spotrs(a, b, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    call f77_potrs(local_uplo,n,nrhs,a,lda,b,ldb,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_potrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_potrs:f77_potrs]].
!> See also: [[mfi_potrs]], [[f77_potrs]].
pure subroutine mfi_dpotrs(a, b, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    call f77_potrs(local_uplo,n,nrhs,a,lda,b,ldb,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_potrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_potrs:f77_potrs]].
!> See also: [[mfi_potrs]], [[f77_potrs]].
pure subroutine mfi_cpotrs(a, b, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    call f77_potrs(local_uplo,n,nrhs,a,lda,b,ldb,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_potrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_potrs:f77_potrs]].
!> See also: [[mfi_potrs]], [[f77_potrs]].
pure subroutine mfi_zpotrs(a, b, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    call f77_potrs(local_uplo,n,nrhs,a,lda,b,ldb,local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_potrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pocon:f77_pocon]].
!> See also: [[mfi_pocon]], [[f77_pocon]].
!> Estimates the reciprocal of the condition number of a real symmetric / complex Hermitian positive definite matrix using the Cholesky factorization computed by ?POTRF
pure subroutine mfi_spocon(a, anorm, rcond, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    integer, pointer :: xwork(:)
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n   = size(a,2)
    allocation_status = 0
    allocate(xwork(n), stat=allocation_status)
    if (allocation_status == 0) allocate(work(3*n), stat=allocation_status)

    if (allocation_status == 0) then
        call f77_pocon(local_uplo, n, a, lda, anorm, rcond, work, xwork, local_info)
    else
        local_info = -1000
    end if

    deallocate(xwork, stat=deallocation_status)
    deallocate(work,  stat=deallocation_status)

    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pocon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pocon:f77_pocon]].
!> See also: [[mfi_pocon]], [[f77_pocon]].
!> Estimates the reciprocal of the condition number of a real symmetric / complex Hermitian positive definite matrix using the Cholesky factorization computed by ?POTRF
pure subroutine mfi_dpocon(a, anorm, rcond, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    integer, pointer :: xwork(:)
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n   = size(a,2)
    allocation_status = 0
    allocate(xwork(n), stat=allocation_status)
    if (allocation_status == 0) allocate(work(3*n), stat=allocation_status)

    if (allocation_status == 0) then
        call f77_pocon(local_uplo, n, a, lda, anorm, rcond, work, xwork, local_info)
    else
        local_info = -1000
    end if

    deallocate(xwork, stat=deallocation_status)
    deallocate(work,  stat=deallocation_status)

    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pocon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pocon:f77_pocon]].
!> See also: [[mfi_pocon]], [[f77_pocon]].
!> Estimates the reciprocal of the condition number of a real symmetric / complex Hermitian positive definite matrix using the Cholesky factorization computed by ?POTRF
pure subroutine mfi_cpocon(a, anorm, rcond, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:)
    real(REAL32), pointer :: xwork(:)
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n   = size(a,2)
    allocation_status = 0
    allocate(xwork(n), stat=allocation_status)
    if (allocation_status == 0) allocate(work(3*n), stat=allocation_status)

    if (allocation_status == 0) then
        call f77_pocon(local_uplo, n, a, lda, anorm, rcond, work, xwork, local_info)
    else
        local_info = -1000
    end if

    deallocate(xwork, stat=deallocation_status)
    deallocate(work,  stat=deallocation_status)

    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pocon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pocon:f77_pocon]].
!> See also: [[mfi_pocon]], [[f77_pocon]].
!> Estimates the reciprocal of the condition number of a real symmetric / complex Hermitian positive definite matrix using the Cholesky factorization computed by ?POTRF
pure subroutine mfi_zpocon(a, anorm, rcond, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:)
    real(REAL64), pointer :: xwork(:)
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n   = size(a,2)
    allocation_status = 0
    allocate(xwork(n), stat=allocation_status)
    if (allocation_status == 0) allocate(work(3*n), stat=allocation_status)

    if (allocation_status == 0) then
        call f77_pocon(local_uplo, n, a, lda, anorm, rcond, work, xwork, local_info)
    else
        local_info = -1000
    end if

    deallocate(xwork, stat=deallocation_status)
    deallocate(work,  stat=deallocation_status)

    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pocon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trtrs:f77_trtrs]].
!> See also: [[mfi_trtrs]], [[f77_trtrs]].
!> Solves a triangular linear system with multiple right-hand sides:
!>
!>     A * X = B  or  A**T * X = B  or  A**H * X = B,
!>
!> where A is a triangular matrix (stored in `a`), and B is overwritten by the solution X.
!>
!> Optional arguments:
!> - `uplo`: 'U' (upper triangular, default) or 'L' (lower triangular)
!> - `trans`: 'N' (no transpose), 'T' (transpose), or 'C' (conjugate transpose, default 'N')
!> - `diag`: 'N' (non-unit diagonal, default) or 'U' (unit diagonal)
!> - `info`: if not present and `info /= 0`, calls [[mfi_error]].
!>
!> The shapes are inferred from `a` (N-by-N) and `b` (N-by-NRHS).
pure subroutine mfi_strtrs(a, b, uplo, trans, diag, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    call f77_trtrs(local_uplo, local_trans, local_diag, n, nrhs, a, lda, b, ldb, local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trtrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trtrs:f77_trtrs]].
!> See also: [[mfi_trtrs]], [[f77_trtrs]].
!> Solves a triangular linear system with multiple right-hand sides:
!>
!>     A * X = B  or  A**T * X = B  or  A**H * X = B,
!>
!> where A is a triangular matrix (stored in `a`), and B is overwritten by the solution X.
!>
!> Optional arguments:
!> - `uplo`: 'U' (upper triangular, default) or 'L' (lower triangular)
!> - `trans`: 'N' (no transpose), 'T' (transpose), or 'C' (conjugate transpose, default 'N')
!> - `diag`: 'N' (non-unit diagonal, default) or 'U' (unit diagonal)
!> - `info`: if not present and `info /= 0`, calls [[mfi_error]].
!>
!> The shapes are inferred from `a` (N-by-N) and `b` (N-by-NRHS).
pure subroutine mfi_dtrtrs(a, b, uplo, trans, diag, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    call f77_trtrs(local_uplo, local_trans, local_diag, n, nrhs, a, lda, b, ldb, local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trtrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trtrs:f77_trtrs]].
!> See also: [[mfi_trtrs]], [[f77_trtrs]].
!> Solves a triangular linear system with multiple right-hand sides:
!>
!>     A * X = B  or  A**T * X = B  or  A**H * X = B,
!>
!> where A is a triangular matrix (stored in `a`), and B is overwritten by the solution X.
!>
!> Optional arguments:
!> - `uplo`: 'U' (upper triangular, default) or 'L' (lower triangular)
!> - `trans`: 'N' (no transpose), 'T' (transpose), or 'C' (conjugate transpose, default 'N')
!> - `diag`: 'N' (non-unit diagonal, default) or 'U' (unit diagonal)
!> - `info`: if not present and `info /= 0`, calls [[mfi_error]].
!>
!> The shapes are inferred from `a` (N-by-N) and `b` (N-by-NRHS).
pure subroutine mfi_ctrtrs(a, b, uplo, trans, diag, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    call f77_trtrs(local_uplo, local_trans, local_diag, n, nrhs, a, lda, b, ldb, local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trtrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trtrs:f77_trtrs]].
!> See also: [[mfi_trtrs]], [[f77_trtrs]].
!> Solves a triangular linear system with multiple right-hand sides:
!>
!>     A * X = B  or  A**T * X = B  or  A**H * X = B,
!>
!> where A is a triangular matrix (stored in `a`), and B is overwritten by the solution X.
!>
!> Optional arguments:
!> - `uplo`: 'U' (upper triangular, default) or 'L' (lower triangular)
!> - `trans`: 'N' (no transpose), 'T' (transpose), or 'C' (conjugate transpose, default 'N')
!> - `diag`: 'N' (non-unit diagonal, default) or 'U' (unit diagonal)
!> - `info`: if not present and `info /= 0`, calls [[mfi_error]].
!>
!> The shapes are inferred from `a` (N-by-N) and `b` (N-by-NRHS).
pure subroutine mfi_ztrtrs(a, b, uplo, trans, diag, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: trans
    character :: local_trans
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    call f77_trtrs(local_uplo, local_trans, local_diag, n, nrhs, a, lda, b, ldb, local_info)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trtrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trcon:f77_trcon]].
!> See also: [[mfi_trcon]], [[f77_trcon]].
!> Estimates the reciprocal of the condition number of a triangular
!> matrix in the 1-norm (`norm='1'`, the default, or `'O'`) or the
!> infinity-norm (`norm='I'`). `uplo` selects the stored triangle
!> (default `'U'`) and `diag` whether the diagonal is unit (default `'N'`).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (`a` has fewer than `n` rows).
pure subroutine mfi_strcon(a, rcond, norm, uplo, diag, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:,:)
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    real(REAL32), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    n = size(a,2)
    lda = max(1,size(a,1))
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    allocation_status = 0
    if (size(a,1) < n) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,3*n)), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(iwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_trcon(local_norm, local_uplo, local_diag, n, a, lda, rcond, work, iwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trcon:f77_trcon]].
!> See also: [[mfi_trcon]], [[f77_trcon]].
!> Estimates the reciprocal of the condition number of a triangular
!> matrix in the 1-norm (`norm='1'`, the default, or `'O'`) or the
!> infinity-norm (`norm='I'`). `uplo` selects the stored triangle
!> (default `'U'`) and `diag` whether the diagonal is unit (default `'N'`).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (`a` has fewer than `n` rows).
pure subroutine mfi_dtrcon(a, rcond, norm, uplo, diag, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:,:)
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    real(REAL64), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    n = size(a,2)
    lda = max(1,size(a,1))
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    allocation_status = 0
    if (size(a,1) < n) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,3*n)), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(iwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_trcon(local_norm, local_uplo, local_diag, n, a, lda, rcond, work, iwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trcon:f77_trcon]].
!> See also: [[mfi_trcon]], [[f77_trcon]].
!> Estimates the reciprocal of the condition number of a triangular
!> matrix in the 1-norm (`norm='1'`, the default, or `'O'`) or the
!> infinity-norm (`norm='I'`). `uplo` selects the stored triangle
!> (default `'U'`) and `diag` whether the diagonal is unit (default `'N'`).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (`a` has fewer than `n` rows).
pure subroutine mfi_ctrcon(a, rcond, norm, uplo, diag, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(:,:)
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    complex(REAL32), allocatable :: work(:)
    real(REAL32), allocatable :: rwork(:)
    n = size(a,2)
    lda = max(1,size(a,1))
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    allocation_status = 0
    if (size(a,1) < n) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(rwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_trcon(local_norm, local_uplo, local_diag, n, a, lda, rcond, work, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trcon:f77_trcon]].
!> See also: [[mfi_trcon]], [[f77_trcon]].
!> Estimates the reciprocal of the condition number of a triangular
!> matrix in the 1-norm (`norm='1'`, the default, or `'O'`) or the
!> infinity-norm (`norm='I'`). `uplo` selects the stored triangle
!> (default `'U'`) and `diag` whether the diagonal is unit (default `'N'`).
!>
!> `info` follows the LAPACK convention; MFI's own errors are `-1000`
!> (allocation failure) and `-1001` (`a` has fewer than `n` rows).
pure subroutine mfi_ztrcon(a, rcond, norm, uplo, diag, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(:,:)
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    complex(REAL64), allocatable :: work(:)
    real(REAL64), allocatable :: rwork(:)
    n = size(a,2)
    lda = max(1,size(a,1))
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    allocation_status = 0
    if (size(a,1) < n) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(rwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_trcon(local_norm, local_uplo, local_diag, n, a, lda, rcond, work, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trcon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trtri:f77_trtri]].
!> See also: [[mfi_trtri]], [[f77_trtri]].
!> Computes the inverse of a triangular matrix. `uplo` selects the stored
!> triangle (default `'U'`) and `diag` whether the diagonal is unit
!> (default `'N'`, i.e. non-unit).
!>
!> `info < 0` reports an illegal argument (LAPACK numbering) and
!> `info > 0` means `A(info,info)` is exactly zero, so A is singular.
!> `-1001` is returned when `a` has fewer than `n` rows.
pure subroutine mfi_strtri(a, uplo, diag, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    if (size(a,1) < n) then
        local_info = -1001
    else
        call f77_trtri(local_uplo, local_diag, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trtri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trtri:f77_trtri]].
!> See also: [[mfi_trtri]], [[f77_trtri]].
!> Computes the inverse of a triangular matrix. `uplo` selects the stored
!> triangle (default `'U'`) and `diag` whether the diagonal is unit
!> (default `'N'`, i.e. non-unit).
!>
!> `info < 0` reports an illegal argument (LAPACK numbering) and
!> `info > 0` means `A(info,info)` is exactly zero, so A is singular.
!> `-1001` is returned when `a` has fewer than `n` rows.
pure subroutine mfi_dtrtri(a, uplo, diag, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    if (size(a,1) < n) then
        local_info = -1001
    else
        call f77_trtri(local_uplo, local_diag, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trtri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trtri:f77_trtri]].
!> See also: [[mfi_trtri]], [[f77_trtri]].
!> Computes the inverse of a triangular matrix. `uplo` selects the stored
!> triangle (default `'U'`) and `diag` whether the diagonal is unit
!> (default `'N'`, i.e. non-unit).
!>
!> `info < 0` reports an illegal argument (LAPACK numbering) and
!> `info > 0` means `A(info,info)` is exactly zero, so A is singular.
!> `-1001` is returned when `a` has fewer than `n` rows.
pure subroutine mfi_ctrtri(a, uplo, diag, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    if (size(a,1) < n) then
        local_info = -1001
    else
        call f77_trtri(local_uplo, local_diag, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trtri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trtri:f77_trtri]].
!> See also: [[mfi_trtri]], [[f77_trtri]].
!> Computes the inverse of a triangular matrix. `uplo` selects the stored
!> triangle (default `'U'`) and `diag` whether the diagonal is unit
!> (default `'N'`, i.e. non-unit).
!>
!> `info < 0` reports an illegal argument (LAPACK numbering) and
!> `info > 0` means `A(info,info)` is exactly zero, so A is singular.
!> `-1001` is returned when `a` has fewer than `n` rows.
pure subroutine mfi_ztrtri(a, uplo, diag, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    if (size(a,1) < n) then
        local_info = -1001
    else
        call f77_trtri(local_uplo, local_diag, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trtri', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trti2:f77_trti2]].
!> See also: [[mfi_trti2]], [[f77_trti2]].
!> Computes the inverse of a triangular matrix. `uplo` selects the stored
!> triangle (default `'U'`) and `diag` whether the diagonal is unit
!> (default `'N'`, i.e. non-unit).
!>
!> `info < 0` reports an illegal argument (LAPACK numbering) and
!> the unblocked `?trti2` never returns positive `info`: an exactly singular
!> matrix yields non-finite entries instead. `-1001` is returned when `a`
!> has fewer than `n` rows.
pure subroutine mfi_strti2(a, uplo, diag, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    if (size(a,1) < n) then
        local_info = -1001
    else
        call f77_trti2(local_uplo, local_diag, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trti2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trti2:f77_trti2]].
!> See also: [[mfi_trti2]], [[f77_trti2]].
!> Computes the inverse of a triangular matrix. `uplo` selects the stored
!> triangle (default `'U'`) and `diag` whether the diagonal is unit
!> (default `'N'`, i.e. non-unit).
!>
!> `info < 0` reports an illegal argument (LAPACK numbering) and
!> the unblocked `?trti2` never returns positive `info`: an exactly singular
!> matrix yields non-finite entries instead. `-1001` is returned when `a`
!> has fewer than `n` rows.
pure subroutine mfi_dtrti2(a, uplo, diag, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    if (size(a,1) < n) then
        local_info = -1001
    else
        call f77_trti2(local_uplo, local_diag, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trti2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trti2:f77_trti2]].
!> See also: [[mfi_trti2]], [[f77_trti2]].
!> Computes the inverse of a triangular matrix. `uplo` selects the stored
!> triangle (default `'U'`) and `diag` whether the diagonal is unit
!> (default `'N'`, i.e. non-unit).
!>
!> `info < 0` reports an illegal argument (LAPACK numbering) and
!> the unblocked `?trti2` never returns positive `info`: an exactly singular
!> matrix yields non-finite entries instead. `-1001` is returned when `a`
!> has fewer than `n` rows.
pure subroutine mfi_ctrti2(a, uplo, diag, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    if (size(a,1) < n) then
        local_info = -1001
    else
        call f77_trti2(local_uplo, local_diag, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trti2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_trti2:f77_trti2]].
!> See also: [[mfi_trti2]], [[f77_trti2]].
!> Computes the inverse of a triangular matrix. `uplo` selects the stored
!> triangle (default `'U'`) and `diag` whether the diagonal is unit
!> (default `'N'`, i.e. non-unit).
!>
!> `info < 0` reports an illegal argument (LAPACK numbering) and
!> the unblocked `?trti2` never returns positive `info`: an exactly singular
!> matrix yields non-finite entries instead. `-1001` is returned when `a`
!> has fewer than `n` rows.
pure subroutine mfi_ztrti2(a, uplo, diag, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    character, intent(in), optional :: diag
    character :: local_diag
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (present(diag)) then
        local_diag = diag
    else
        local_diag = 'N'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    if (size(a,1) < n) then
        local_info = -1001
    else
        call f77_trti2(local_uplo, local_diag, n, a, lda, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_trti2', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sytrf:f77_sytrf]].
!> See also: [[mfi_sytrf]], [[f77_sytrf]].
!> Computes the factorization of a symmetric matrix using the Bunch-Kaufman diagonal pivoting method
!> 
!> The factorization has the form:
!> - A = U*D*U**T (if uplo='U') or 
!> - A = L*D*L**T (if uplo='L')
!> 
!> where U (or L) is a product of permutation and unit upper (lower) triangular matrices,
!> and D is block diagonal with 1-by-1 and 2-by-2 diagonal blocks.
!>
!> Parameters:
!> - `a` (inout): On entry, the symmetric matrix A. On exit, the block diagonal matrix D 
!>                and the multipliers used to obtain the factor U or L.
!> - `uplo` (in, optional): Specifies whether the upper ('U') or lower ('L') triangular part 
!>                of the symmetric matrix A is stored. Default: 'U'
!> - `ipiv` (out, optional): The pivot indices that define the permutation matrix P. 
!>                If ipiv is not provided, it will be allocated internally.
!> - `info` (out, optional): Output status: 0 for success, < 0 for illegal argument, 
!>                > 0 if D(k,k) is exactly zero.
pure subroutine mfi_ssytrf(a, uplo, ipiv, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    real(REAL32) :: s_work(1)  ! Work array for workspace query
    integer, pointer :: local_ipiv(:)
    real(REAL32), pointer :: work(:)
    local_ipiv => null()
    work => null()
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    allocation_status = 0

    if (present(ipiv)) then
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_sytrf(local_uplo, n, a, lda, local_ipiv, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(s_work(1)))
    if (allocation_status == 0) then
        allocate(work(lwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_sytrf(local_uplo, n, a, lda, local_ipiv, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (.not. present(ipiv)) then
        if (associated(local_ipiv)) deallocate(local_ipiv, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sytrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sytrf:f77_sytrf]].
!> See also: [[mfi_sytrf]], [[f77_sytrf]].
!> Computes the factorization of a symmetric matrix using the Bunch-Kaufman diagonal pivoting method
!> 
!> The factorization has the form:
!> - A = U*D*U**T (if uplo='U') or 
!> - A = L*D*L**T (if uplo='L')
!> 
!> where U (or L) is a product of permutation and unit upper (lower) triangular matrices,
!> and D is block diagonal with 1-by-1 and 2-by-2 diagonal blocks.
!>
!> Parameters:
!> - `a` (inout): On entry, the symmetric matrix A. On exit, the block diagonal matrix D 
!>                and the multipliers used to obtain the factor U or L.
!> - `uplo` (in, optional): Specifies whether the upper ('U') or lower ('L') triangular part 
!>                of the symmetric matrix A is stored. Default: 'U'
!> - `ipiv` (out, optional): The pivot indices that define the permutation matrix P. 
!>                If ipiv is not provided, it will be allocated internally.
!> - `info` (out, optional): Output status: 0 for success, < 0 for illegal argument, 
!>                > 0 if D(k,k) is exactly zero.
pure subroutine mfi_dsytrf(a, uplo, ipiv, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    real(REAL64) :: s_work(1)  ! Work array for workspace query
    integer, pointer :: local_ipiv(:)
    real(REAL64), pointer :: work(:)
    local_ipiv => null()
    work => null()
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    n = size(a,2)
    allocation_status = 0

    if (present(ipiv)) then
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_sytrf(local_uplo, n, a, lda, local_ipiv, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(s_work(1)))
    if (allocation_status == 0) then
        allocate(work(lwork), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_sytrf(local_uplo, n, a, lda, local_ipiv, work, lwork, local_info)
    else
        local_info = -1000
    end if
    if (associated(work)) deallocate(work, stat=deallocation_status)

    ! Error handling
404 continue
    if (.not. present(ipiv)) then
        if (associated(local_ipiv)) deallocate(local_ipiv, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sytrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gecon:f77_gecon]].
!> See also: [[mfi_gecon]], [[f77_gecon]].
!> Estimates the reciprocal of the condition number of a general matrix
!> in the 1-norm (`norm='1'`, the default, or `'O'`) or the infinity-norm
!> (`norm='I'`), using the LU factorization computed by `?getrf` (A must
!> already be factored). `anorm` is the norm of the original matrix.
!
!> When `a` has more rows than columns, only its leading `n x n` block is
!> used (as in LAPACK95).
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1000`
!> (allocation failure).
pure subroutine mfi_sgecon(a, anorm, rcond, norm, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(in) :: a(:,:)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    real(REAL32), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    n = size(a,2)
    lda = max(1,size(a,1))
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    allocation_status = 0
    allocate(work(max(1,4*n)), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(iwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gecon(local_norm, n, a, lda, anorm, rcond, work, iwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gecon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gecon:f77_gecon]].
!> See also: [[mfi_gecon]], [[f77_gecon]].
!> Estimates the reciprocal of the condition number of a general matrix
!> in the 1-norm (`norm='1'`, the default, or `'O'`) or the infinity-norm
!> (`norm='I'`), using the LU factorization computed by `?getrf` (A must
!> already be factored). `anorm` is the norm of the original matrix.
!
!> When `a` has more rows than columns, only its leading `n x n` block is
!> used (as in LAPACK95).
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1000`
!> (allocation failure).
pure subroutine mfi_dgecon(a, anorm, rcond, norm, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(in) :: a(:,:)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    real(REAL64), allocatable :: work(:)
    integer, allocatable :: iwork(:)
    n = size(a,2)
    lda = max(1,size(a,1))
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    allocation_status = 0
    allocate(work(max(1,4*n)), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(iwork(max(1,n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gecon(local_norm, n, a, lda, anorm, rcond, work, iwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(iwork)) deallocate(iwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gecon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gecon:f77_gecon]].
!> See also: [[mfi_gecon]], [[f77_gecon]].
!> Estimates the reciprocal of the condition number of a general matrix
!> in the 1-norm (`norm='1'`, the default, or `'O'`) or the infinity-norm
!> (`norm='I'`), using the LU factorization computed by `?getrf` (A must
!> already be factored). `anorm` is the norm of the original matrix.
!
!> When `a` has more rows than columns, only its leading `n x n` block is
!> used (as in LAPACK95).
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1000`
!> (allocation failure).
pure subroutine mfi_cgecon(a, anorm, rcond, norm, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(in) :: a(:,:)
    real(REAL32), intent(in) :: anorm
    real(REAL32), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    complex(REAL32), allocatable :: work(:)
    real(REAL32), allocatable :: rwork(:)
    n = size(a,2)
    lda = max(1,size(a,1))
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    allocation_status = 0
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(rwork(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gecon(local_norm, n, a, lda, anorm, rcond, work, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gecon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gecon:f77_gecon]].
!> See also: [[mfi_gecon]], [[f77_gecon]].
!> Estimates the reciprocal of the condition number of a general matrix
!> in the 1-norm (`norm='1'`, the default, or `'O'`) or the infinity-norm
!> (`norm='I'`), using the LU factorization computed by `?getrf` (A must
!> already be factored). `anorm` is the norm of the original matrix.
!
!> When `a` has more rows than columns, only its leading `n x n` block is
!> used (as in LAPACK95).
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1000`
!> (allocation failure).
pure subroutine mfi_zgecon(a, anorm, rcond, norm, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(in) :: a(:,:)
    real(REAL64), intent(in) :: anorm
    real(REAL64), intent(out) :: rcond
    character, intent(in), optional :: norm
    character :: local_norm
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, allocation_status, deallocation_status
    complex(REAL64), allocatable :: work(:)
    real(REAL64), allocatable :: rwork(:)
    n = size(a,2)
    lda = max(1,size(a,1))
    if (present(norm)) then
        local_norm = norm
    else
        local_norm = '1'
    end if
    allocation_status = 0
    allocate(work(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(rwork(max(1,2*n)), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_gecon(local_norm, n, a, lda, anorm, rcond, work, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (allocated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gecon', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gesv:f77_gesv]].
!> See also: [[mfi_gesv]], [[f77_gesv]].
pure subroutine mfi_sgesv(a, b, ipiv, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    allocation_status = 0
    if (present(ipiv)) then
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_gesv(n,nrhs,a,lda,local_ipiv,b,ldb,local_info)
    else
        local_info = -1000
    end if
    if (.not. present(ipiv)) then
        deallocate(local_ipiv, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gesv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gesv:f77_gesv]].
!> See also: [[mfi_gesv]], [[f77_gesv]].
pure subroutine mfi_dgesv(a, b, ipiv, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    allocation_status = 0
    if (present(ipiv)) then
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_gesv(n,nrhs,a,lda,local_ipiv,b,ldb,local_info)
    else
        local_info = -1000
    end if
    if (.not. present(ipiv)) then
        deallocate(local_ipiv, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gesv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gesv:f77_gesv]].
!> See also: [[mfi_gesv]], [[f77_gesv]].
pure subroutine mfi_cgesv(a, b, ipiv, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    allocation_status = 0
    if (present(ipiv)) then
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_gesv(n,nrhs,a,lda,local_ipiv,b,ldb,local_info)
    else
        local_info = -1000
    end if
    if (.not. present(ipiv)) then
        deallocate(local_ipiv, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gesv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gesv:f77_gesv]].
!> See also: [[mfi_gesv]], [[f77_gesv]].
pure subroutine mfi_zgesv(a, b, ipiv, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    allocation_status = 0
    if (present(ipiv)) then
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
    end if
    if (allocation_status == 0) then
        call f77_gesv(n,nrhs,a,lda,local_ipiv,b,ldb,local_info)
    else
        local_info = -1000
    end if
    if (.not. present(ipiv)) then
        deallocate(local_ipiv, stat=deallocation_status)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gesv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gtsv:f77_gtsv]].
!> See also: [[mfi_gtsv]], [[f77_gtsv]].
!> Solves the tridiagonal linear system \( A X = B \).
pure subroutine mfi_sgtsv(dl, d, du, b, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: dl(:)
    real(REAL32), intent(inout) :: d(:)
    real(REAL32), intent(inout) :: du(:)
    real(REAL32), intent(inout) :: b(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    ldb = max(1,size(b,1))
    n = size(d)
    nrhs = size(b,2)
    if (size(b,1) < max(1,n) .or. size(dl) < max(0,n-1) .or. size(du) < max(0,n-1)) then
        local_info = -1001
    else
        call f77_gtsv(n,nrhs,dl,d,du,b,ldb,local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gtsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gtsv:f77_gtsv]].
!> See also: [[mfi_gtsv]], [[f77_gtsv]].
!> Solves the tridiagonal linear system \( A X = B \).
pure subroutine mfi_dgtsv(dl, d, du, b, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: dl(:)
    real(REAL64), intent(inout) :: d(:)
    real(REAL64), intent(inout) :: du(:)
    real(REAL64), intent(inout) :: b(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    ldb = max(1,size(b,1))
    n = size(d)
    nrhs = size(b,2)
    if (size(b,1) < max(1,n) .or. size(dl) < max(0,n-1) .or. size(du) < max(0,n-1)) then
        local_info = -1001
    else
        call f77_gtsv(n,nrhs,dl,d,du,b,ldb,local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gtsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gtsv:f77_gtsv]].
!> See also: [[mfi_gtsv]], [[f77_gtsv]].
!> Solves the tridiagonal linear system \( A X = B \).
pure subroutine mfi_cgtsv(dl, d, du, b, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: dl(:)
    complex(REAL32), intent(inout) :: d(:)
    complex(REAL32), intent(inout) :: du(:)
    complex(REAL32), intent(inout) :: b(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    ldb = max(1,size(b,1))
    n = size(d)
    nrhs = size(b,2)
    if (size(b,1) < max(1,n) .or. size(dl) < max(0,n-1) .or. size(du) < max(0,n-1)) then
        local_info = -1001
    else
        call f77_gtsv(n,nrhs,dl,d,du,b,ldb,local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gtsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gtsv:f77_gtsv]].
!> See also: [[mfi_gtsv]], [[f77_gtsv]].
!> Solves the tridiagonal linear system \( A X = B \).
pure subroutine mfi_zgtsv(dl, d, du, b, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: dl(:)
    complex(REAL64), intent(inout) :: d(:)
    complex(REAL64), intent(inout) :: du(:)
    complex(REAL64), intent(inout) :: b(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    ldb = max(1,size(b,1))
    n = size(d)
    nrhs = size(b,2)
    if (size(b,1) < max(1,n) .or. size(dl) < max(0,n-1) .or. size(du) < max(0,n-1)) then
        local_info = -1001
    else
        call f77_gtsv(n,nrhs,dl,d,du,b,ldb,local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gtsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gttrf:f77_gttrf]].
!> See also: [[mfi_gttrf]], [[f77_gttrf]].
!> Computes the LU factorization of a general tridiagonal matrix using
!> partial pivoting: `dl`, `d`, `du` are overwritten with the factors,
!> `du2` holds the second superdiagonal and `ipiv` the pivot indices.
!>
!> `info` follows the LAPACK convention (`> 0`: U(i,i) is exactly zero);
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (buffer
!> too short).
pure subroutine mfi_sgttrf(dl, d, du, du2, ipiv, info)
    real(REAL32), intent(inout) :: dl(:)
    real(REAL32), intent(inout) :: d(:)
    real(REAL32), intent(inout) :: du(:)
    real(REAL32), intent(out) :: du2(:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    n = size(d)
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. size(du2) < max(0,n-2)) then
        local_info = -1001
        goto 404
    end if
    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    call f77_gttrf(n, dl, d, du, du2, local_ipiv, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gttrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gttrf:f77_gttrf]].
!> See also: [[mfi_gttrf]], [[f77_gttrf]].
!> Computes the LU factorization of a general tridiagonal matrix using
!> partial pivoting: `dl`, `d`, `du` are overwritten with the factors,
!> `du2` holds the second superdiagonal and `ipiv` the pivot indices.
!>
!> `info` follows the LAPACK convention (`> 0`: U(i,i) is exactly zero);
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (buffer
!> too short).
pure subroutine mfi_dgttrf(dl, d, du, du2, ipiv, info)
    real(REAL64), intent(inout) :: dl(:)
    real(REAL64), intent(inout) :: d(:)
    real(REAL64), intent(inout) :: du(:)
    real(REAL64), intent(out) :: du2(:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    n = size(d)
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. size(du2) < max(0,n-2)) then
        local_info = -1001
        goto 404
    end if
    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    call f77_gttrf(n, dl, d, du, du2, local_ipiv, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gttrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gttrf:f77_gttrf]].
!> See also: [[mfi_gttrf]], [[f77_gttrf]].
!> Computes the LU factorization of a general tridiagonal matrix using
!> partial pivoting: `dl`, `d`, `du` are overwritten with the factors,
!> `du2` holds the second superdiagonal and `ipiv` the pivot indices.
!>
!> `info` follows the LAPACK convention (`> 0`: U(i,i) is exactly zero);
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (buffer
!> too short).
pure subroutine mfi_cgttrf(dl, d, du, du2, ipiv, info)
    complex(REAL32), intent(inout) :: dl(:)
    complex(REAL32), intent(inout) :: d(:)
    complex(REAL32), intent(inout) :: du(:)
    complex(REAL32), intent(out) :: du2(:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    n = size(d)
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. size(du2) < max(0,n-2)) then
        local_info = -1001
        goto 404
    end if
    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    call f77_gttrf(n, dl, d, du, du2, local_ipiv, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gttrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gttrf:f77_gttrf]].
!> See also: [[mfi_gttrf]], [[f77_gttrf]].
!> Computes the LU factorization of a general tridiagonal matrix using
!> partial pivoting: `dl`, `d`, `du` are overwritten with the factors,
!> `du2` holds the second superdiagonal and `ipiv` the pivot indices.
!>
!> `info` follows the LAPACK convention (`> 0`: U(i,i) is exactly zero);
!> MFI's own errors are `-1000` (allocation failure) and `-1001` (buffer
!> too short).
pure subroutine mfi_zgttrf(dl, d, du, du2, ipiv, info)
    complex(REAL64), intent(inout) :: dl(:)
    complex(REAL64), intent(inout) :: d(:)
    complex(REAL64), intent(inout) :: du(:)
    complex(REAL64), intent(out) :: du2(:)
    integer, intent(out), optional, target :: ipiv(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    n = size(d)
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. size(du2) < max(0,n-2)) then
        local_info = -1001
        goto 404
    end if
    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    call f77_gttrf(n, dl, d, du, du2, local_ipiv, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gttrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gttrs:f77_gttrs]].
!> See also: [[mfi_gttrs]], [[f77_gttrs]].
!> Solves \( A X = B \) (`trans='N'`, the default), \( A^T X = B \)
!> (`trans='T'`, or `'C'` for real types) or \( A^H X = B \) (`'C'` for
!> complex types) using the factors from [[mfi_gttrf]].
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (buffer too short).
pure subroutine mfi_sgttrs(dl, d, du, du2, ipiv, b, trans, info)
    real(REAL32), intent(in) :: dl(:)
    real(REAL32), intent(in) :: d(:)
    real(REAL32), intent(in) :: du(:)
    real(REAL32), intent(in) :: du2(:)
    integer, intent(in) :: ipiv(:)
    real(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. &
        size(du2) < max(0,n-2) .or. size(ipiv) < n .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else
        call f77_gttrs(local_trans, n, nrhs, dl, d, du, du2, ipiv, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gttrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gttrs:f77_gttrs]].
!> See also: [[mfi_gttrs]], [[f77_gttrs]].
!> Solves \( A X = B \) (`trans='N'`, the default), \( A^T X = B \)
!> (`trans='T'`, or `'C'` for real types) or \( A^H X = B \) (`'C'` for
!> complex types) using the factors from [[mfi_gttrf]].
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (buffer too short).
pure subroutine mfi_dgttrs(dl, d, du, du2, ipiv, b, trans, info)
    real(REAL64), intent(in) :: dl(:)
    real(REAL64), intent(in) :: d(:)
    real(REAL64), intent(in) :: du(:)
    real(REAL64), intent(in) :: du2(:)
    integer, intent(in) :: ipiv(:)
    real(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. &
        size(du2) < max(0,n-2) .or. size(ipiv) < n .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else
        call f77_gttrs(local_trans, n, nrhs, dl, d, du, du2, ipiv, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gttrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gttrs:f77_gttrs]].
!> See also: [[mfi_gttrs]], [[f77_gttrs]].
!> Solves \( A X = B \) (`trans='N'`, the default), \( A^T X = B \)
!> (`trans='T'`, or `'C'` for real types) or \( A^H X = B \) (`'C'` for
!> complex types) using the factors from [[mfi_gttrf]].
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (buffer too short).
pure subroutine mfi_cgttrs(dl, d, du, du2, ipiv, b, trans, info)
    complex(REAL32), intent(in) :: dl(:)
    complex(REAL32), intent(in) :: d(:)
    complex(REAL32), intent(in) :: du(:)
    complex(REAL32), intent(in) :: du2(:)
    integer, intent(in) :: ipiv(:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. &
        size(du2) < max(0,n-2) .or. size(ipiv) < n .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else
        call f77_gttrs(local_trans, n, nrhs, dl, d, du, du2, ipiv, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gttrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_gttrs:f77_gttrs]].
!> See also: [[mfi_gttrs]], [[f77_gttrs]].
!> Solves \( A X = B \) (`trans='N'`, the default), \( A^T X = B \)
!> (`trans='T'`, or `'C'` for real types) or \( A^H X = B \) (`'C'` for
!> complex types) using the factors from [[mfi_gttrf]].
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (buffer too short).
pure subroutine mfi_zgttrs(dl, d, du, du2, ipiv, b, trans, info)
    complex(REAL64), intent(in) :: dl(:)
    complex(REAL64), intent(in) :: d(:)
    complex(REAL64), intent(in) :: du(:)
    complex(REAL64), intent(in) :: du2(:)
    integer, intent(in) :: ipiv(:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: trans
    character :: local_trans
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    if (present(trans)) then
        local_trans = trans
    else
        local_trans = 'N'
    end if
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (size(dl) < max(0,n-1) .or. size(du) < max(0,n-1) .or. &
        size(du2) < max(0,n-2) .or. size(ipiv) < n .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else
        call f77_gttrs(local_trans, n, nrhs, dl, d, du, du2, ipiv, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_gttrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hesv:f77_hesv]].
!> See also: [[mfi_hesv]], [[f77_hesv]].
!> Solves the linear system \( A X = B \) for a Hermitian indefinite matrix A.
pure subroutine mfi_chesv(a, b, ipiv, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    complex(REAL32), pointer :: work(:)
    complex(REAL32) :: s_work(1)
    local_ipiv => null()
    work => null()
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (size(b,1) < max(1,n)) then
        local_info = -1001
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_hesv(local_uplo,n,nrhs,a,lda,local_ipiv,b,ldb,s_work,lwork,local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_hesv(local_uplo,n,nrhs,a,lda,local_ipiv,b,ldb,work,lwork,local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hesv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hesv:f77_hesv]].
!> See also: [[mfi_hesv]], [[f77_hesv]].
!> Solves the linear system \( A X = B \) for a Hermitian indefinite matrix A.
pure subroutine mfi_zhesv(a, b, ipiv, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    complex(REAL64), pointer :: work(:)
    complex(REAL64) :: s_work(1)
    local_ipiv => null()
    work => null()
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (size(b,1) < max(1,n)) then
        local_info = -1001
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_hesv(local_uplo,n,nrhs,a,lda,local_ipiv,b,ldb,s_work,lwork,local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_hesv(local_uplo,n,nrhs,a,lda,local_ipiv,b,ldb,work,lwork,local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_hesv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_posv:f77_posv]].
!> See also: [[mfi_posv]], [[f77_posv]].
!> Solves the linear system \( A X = B \) for a symmetric/Hermitian
!> positive definite matrix A.
pure subroutine mfi_sposv(a, b, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    if (size(b,1) < max(1,n)) then
        local_info = -1001
    else
        call f77_posv(local_uplo,n,nrhs,a,lda,b,ldb,local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_posv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_posv:f77_posv]].
!> See also: [[mfi_posv]], [[f77_posv]].
!> Solves the linear system \( A X = B \) for a symmetric/Hermitian
!> positive definite matrix A.
pure subroutine mfi_dposv(a, b, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    if (size(b,1) < max(1,n)) then
        local_info = -1001
    else
        call f77_posv(local_uplo,n,nrhs,a,lda,b,ldb,local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_posv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_posv:f77_posv]].
!> See also: [[mfi_posv]], [[f77_posv]].
!> Solves the linear system \( A X = B \) for a symmetric/Hermitian
!> positive definite matrix A.
pure subroutine mfi_cposv(a, b, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    if (size(b,1) < max(1,n)) then
        local_info = -1001
    else
        call f77_posv(local_uplo,n,nrhs,a,lda,b,ldb,local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_posv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_posv:f77_posv]].
!> See also: [[mfi_posv]], [[f77_posv]].
!> Solves the linear system \( A X = B \) for a symmetric/Hermitian
!> positive definite matrix A.
pure subroutine mfi_zposv(a, b, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    if (size(b,1) < max(1,n)) then
        local_info = -1001
    else
        call f77_posv(local_uplo,n,nrhs,a,lda,b,ldb,local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_posv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ppsv:f77_ppsv]].
!> See also: [[mfi_ppsv]], [[f77_ppsv]].
!> Solves the positive definite system \( A X = B \) with `A` in packed
!> storage (`ap`, `n(n+1)/2` elements).
!>
!> Like LAPACK95, `n` is derived from `ap` (the largest `n` with
!> `n(n+1)/2 <= size(ap)`), so `b` may have more than `n` rows.
!>
!> `ap` is overwritten with the Cholesky factor. `info` follows the LAPACK
!> convention (`> 0`: the leading minor is not positive definite); MFI's
!> own errors are `-1001` (invalid `uplo` or `b` with fewer than `n` rows).
pure subroutine mfi_sppsv(ap, b, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: ap(:)
    real(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap), corrected for rounding
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(b,1) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_ppsv(local_uplo, n, nrhs, ap, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ppsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ppsv:f77_ppsv]].
!> See also: [[mfi_ppsv]], [[f77_ppsv]].
!> Solves the positive definite system \( A X = B \) with `A` in packed
!> storage (`ap`, `n(n+1)/2` elements).
!>
!> Like LAPACK95, `n` is derived from `ap` (the largest `n` with
!> `n(n+1)/2 <= size(ap)`), so `b` may have more than `n` rows.
!>
!> `ap` is overwritten with the Cholesky factor. `info` follows the LAPACK
!> convention (`> 0`: the leading minor is not positive definite); MFI's
!> own errors are `-1001` (invalid `uplo` or `b` with fewer than `n` rows).
pure subroutine mfi_dppsv(ap, b, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: ap(:)
    real(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap), corrected for rounding
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(b,1) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_ppsv(local_uplo, n, nrhs, ap, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ppsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ppsv:f77_ppsv]].
!> See also: [[mfi_ppsv]], [[f77_ppsv]].
!> Solves the positive definite system \( A X = B \) with `A` in packed
!> storage (`ap`, `n(n+1)/2` elements).
!>
!> Like LAPACK95, `n` is derived from `ap` (the largest `n` with
!> `n(n+1)/2 <= size(ap)`), so `b` may have more than `n` rows.
!>
!> `ap` is overwritten with the Cholesky factor. `info` follows the LAPACK
!> convention (`> 0`: the leading minor is not positive definite); MFI's
!> own errors are `-1001` (invalid `uplo` or `b` with fewer than `n` rows).
pure subroutine mfi_cppsv(ap, b, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: ap(:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap), corrected for rounding
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(b,1) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_ppsv(local_uplo, n, nrhs, ap, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ppsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ppsv:f77_ppsv]].
!> See also: [[mfi_ppsv]], [[f77_ppsv]].
!> Solves the positive definite system \( A X = B \) with `A` in packed
!> storage (`ap`, `n(n+1)/2` elements).
!>
!> Like LAPACK95, `n` is derived from `ap` (the largest `n` with
!> `n(n+1)/2 <= size(ap)`), so `b` may have more than `n` rows.
!>
!> `ap` is overwritten with the Cholesky factor. `info` follows the LAPACK
!> convention (`> 0`: the leading minor is not positive definite); MFI's
!> own errors are `-1001` (invalid `uplo` or `b` with fewer than `n` rows).
pure subroutine mfi_zppsv(ap, b, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: ap(:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap), corrected for rounding
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(b,1) < n) then
        local_info = -1001
    else if (n == 0) then
        local_info = 0
    else
        call f77_ppsv(local_uplo, n, nrhs, ap, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ppsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_spsv:f77_spsv]].
!> See also: [[mfi_spsv]], [[f77_spsv]].
!> Solves the symmetric indefinite system \( A X = B \) with `A` in packed
!> storage (`ap`, `n(n+1)/2` elements and `n` derived from it, as in
!> LAPACK95).
!>
!> `ap` is overwritten with the factors. `ipiv` (optional) receives the
!> pivots. `info` follows the LAPACK convention (`> 0`: D(i,i) is exactly
!> zero); MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid `uplo`, or short `b`/`ipiv`).
pure subroutine mfi_sspsv(ap, b, ipiv, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: ap(:)
    real(REAL32), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap), corrected for rounding
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    call f77_spsv(local_uplo, n, nrhs, ap, local_ipiv, b, ldb, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_spsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_spsv:f77_spsv]].
!> See also: [[mfi_spsv]], [[f77_spsv]].
!> Solves the symmetric indefinite system \( A X = B \) with `A` in packed
!> storage (`ap`, `n(n+1)/2` elements and `n` derived from it, as in
!> LAPACK95).
!>
!> `ap` is overwritten with the factors. `ipiv` (optional) receives the
!> pivots. `info` follows the LAPACK convention (`> 0`: D(i,i) is exactly
!> zero); MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid `uplo`, or short `b`/`ipiv`).
pure subroutine mfi_dspsv(ap, b, ipiv, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: ap(:)
    real(REAL64), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap), corrected for rounding
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    call f77_spsv(local_uplo, n, nrhs, ap, local_ipiv, b, ldb, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_spsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_spsv:f77_spsv]].
!> See also: [[mfi_spsv]], [[f77_spsv]].
!> Solves the symmetric indefinite system \( A X = B \) with `A` in packed
!> storage (`ap`, `n(n+1)/2` elements and `n` derived from it, as in
!> LAPACK95).
!>
!> `ap` is overwritten with the factors. `ipiv` (optional) receives the
!> pivots. `info` follows the LAPACK convention (`> 0`: D(i,i) is exactly
!> zero); MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid `uplo`, or short `b`/`ipiv`).
pure subroutine mfi_cspsv(ap, b, ipiv, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: ap(:)
    complex(REAL32), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap), corrected for rounding
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    call f77_spsv(local_uplo, n, nrhs, ap, local_ipiv, b, ldb, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_spsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_spsv:f77_spsv]].
!> See also: [[mfi_spsv]], [[f77_spsv]].
!> Solves the symmetric indefinite system \( A X = B \) with `A` in packed
!> storage (`ap`, `n(n+1)/2` elements and `n` derived from it, as in
!> LAPACK95).
!>
!> `ap` is overwritten with the factors. `ipiv` (optional) receives the
!> pivots. `info` follows the LAPACK convention (`> 0`: D(i,i) is exactly
!> zero); MFI's own errors are `-1000` (allocation failure) and `-1001`
!> (invalid `uplo`, or short `b`/`ipiv`).
pure subroutine mfi_zspsv(ap, b, ipiv, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: ap(:)
    complex(REAL64), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb, apn, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    local_ipiv => null()
    apn = size(ap)
    ! Largest n with n(n+1)/2 <= size(ap), corrected for rounding
    n = int((-1.0_wp + sqrt(1.0_wp + 8.0_wp*real(apn, wp)))/2.0_wp)
    do while (n > 0 .and. int(n,int64)*(int(n,int64)+1)/2 > int(apn,int64))
        n = n - 1
    end do
    do while (int(n+1,int64)*(int(n+2,int64))/2 <= int(apn,int64))
        n = n + 1
    end do
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('UuLl', local_uplo) == 0 .or. size(b,1) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    call f77_spsv(local_uplo, n, nrhs, ap, local_ipiv, b, ldb, local_info)

    ! Error handling
 404 continue
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_spsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ptsv:f77_ptsv]].
!> See also: [[mfi_ptsv]], [[f77_ptsv]].
!> Solves the tridiagonal linear system \( A X = B \) for a positive
!> definite matrix A.
pure subroutine mfi_sptsv(d, e, b, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: d(:)
    real(REAL32), intent(inout) :: e(:)
    real(REAL32), intent(inout) :: b(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    ldb = max(1,size(b,1))
    n = size(d)
    nrhs = size(b,2)
    if (size(b,1) < max(1,n) .or. size(e) < max(0,n-1)) then
        local_info = -1001
    else
        call f77_ptsv(n,nrhs,d,e,b,ldb,local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ptsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ptsv:f77_ptsv]].
!> See also: [[mfi_ptsv]], [[f77_ptsv]].
!> Solves the tridiagonal linear system \( A X = B \) for a positive
!> definite matrix A.
pure subroutine mfi_dptsv(d, e, b, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: d(:)
    real(REAL64), intent(inout) :: e(:)
    real(REAL64), intent(inout) :: b(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    ldb = max(1,size(b,1))
    n = size(d)
    nrhs = size(b,2)
    if (size(b,1) < max(1,n) .or. size(e) < max(0,n-1)) then
        local_info = -1001
    else
        call f77_ptsv(n,nrhs,d,e,b,ldb,local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ptsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ptsv:f77_ptsv]].
!> See also: [[mfi_ptsv]], [[f77_ptsv]].
!> Solves the tridiagonal linear system \( A X = B \) for a positive
!> definite matrix A.
pure subroutine mfi_cptsv(d, e, b, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: d(:)
    complex(REAL32), intent(inout) :: e(:)
    complex(REAL32), intent(inout) :: b(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    ldb = max(1,size(b,1))
    n = size(d)
    nrhs = size(b,2)
    if (size(b,1) < max(1,n) .or. size(e) < max(0,n-1)) then
        local_info = -1001
    else
        call f77_ptsv(n,nrhs,d,e,b,ldb,local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ptsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_ptsv:f77_ptsv]].
!> See also: [[mfi_ptsv]], [[f77_ptsv]].
!> Solves the tridiagonal linear system \( A X = B \) for a positive
!> definite matrix A.
pure subroutine mfi_zptsv(d, e, b, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: d(:)
    complex(REAL64), intent(inout) :: e(:)
    complex(REAL64), intent(inout) :: b(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    ldb = max(1,size(b,1))
    n = size(d)
    nrhs = size(b,2)
    if (size(b,1) < max(1,n) .or. size(e) < max(0,n-1)) then
        local_info = -1001
    else
        call f77_ptsv(n,nrhs,d,e,b,ldb,local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_ptsv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pttrf:f77_pttrf]].
!> See also: [[mfi_pttrf]], [[f77_pttrf]].
!> Computes the Cholesky factorization \( A = L D L^T \) ( \( L D L^H \) for
!> complex types) of a positive
!> definite tridiagonal matrix: `d` holds the diagonal, `e` the
!> subdiagonal (real for real types, complex for complex ones).
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor of that
!> order is not positive definite); MFI's own error is `-1001` when `e` has
!> fewer than `max(0, n-1)` elements.
pure subroutine mfi_spttrf(d, e, info)
    real(REAL32), intent(inout) :: d(:)
    real(REAL32), intent(inout) :: e(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n
    n = size(d)
    if (size(e) < max(0,n-1)) then
        local_info = -1001
    else
        call f77_pttrf(n, d, e, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pttrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pttrf:f77_pttrf]].
!> See also: [[mfi_pttrf]], [[f77_pttrf]].
!> Computes the Cholesky factorization \( A = L D L^T \) ( \( L D L^H \) for
!> complex types) of a positive
!> definite tridiagonal matrix: `d` holds the diagonal, `e` the
!> subdiagonal (real for real types, complex for complex ones).
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor of that
!> order is not positive definite); MFI's own error is `-1001` when `e` has
!> fewer than `max(0, n-1)` elements.
pure subroutine mfi_dpttrf(d, e, info)
    real(REAL64), intent(inout) :: d(:)
    real(REAL64), intent(inout) :: e(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n
    n = size(d)
    if (size(e) < max(0,n-1)) then
        local_info = -1001
    else
        call f77_pttrf(n, d, e, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pttrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pttrf:f77_pttrf]].
!> See also: [[mfi_pttrf]], [[f77_pttrf]].
!> Computes the Cholesky factorization \( A = L D L^T \) ( \( L D L^H \) for
!> complex types) of a positive
!> definite tridiagonal matrix: `d` holds the diagonal, `e` the
!> subdiagonal (real for real types, complex for complex ones).
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor of that
!> order is not positive definite); MFI's own error is `-1001` when `e` has
!> fewer than `max(0, n-1)` elements.
pure subroutine mfi_cpttrf(d, e, info)
    real(REAL32), intent(inout) :: d(:)
    complex(REAL32), intent(inout) :: e(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n
    n = size(d)
    if (size(e) < max(0,n-1)) then
        local_info = -1001
    else
        call f77_pttrf(n, d, e, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pttrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pttrf:f77_pttrf]].
!> See also: [[mfi_pttrf]], [[f77_pttrf]].
!> Computes the Cholesky factorization \( A = L D L^T \) ( \( L D L^H \) for
!> complex types) of a positive
!> definite tridiagonal matrix: `d` holds the diagonal, `e` the
!> subdiagonal (real for real types, complex for complex ones).
!>
!> `info` follows the LAPACK convention (`> 0`: the leading minor of that
!> order is not positive definite); MFI's own error is `-1001` when `e` has
!> fewer than `max(0, n-1)` elements.
pure subroutine mfi_zpttrf(d, e, info)
    real(REAL64), intent(inout) :: d(:)
    complex(REAL64), intent(inout) :: e(:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n
    n = size(d)
    if (size(e) < max(0,n-1)) then
        local_info = -1001
    else
        call f77_pttrf(n, d, e, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pttrf', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pttrs:f77_pttrs]].
!> See also: [[mfi_pttrs]], [[f77_pttrs]].
!> Solves the tridiagonal system \( A X = B \) using the factors from
!> [[mfi_pttrf]]. `d` is real for all types, `e` real (s/d) or complex
!> (c/z). For complex types `uplo` (default `'U'`) selects the factor form.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (short `e` or `b`).
pure subroutine mfi_spttrs(d, e, b, info)
    real(REAL32), intent(in) :: d(:)
    real(REAL32), intent(in) :: e(:)
    real(REAL32), intent(inout) :: b(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (size(e) < max(0,n-1) .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else
        call f77_pttrs(n, nrhs, d, e, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pttrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pttrs:f77_pttrs]].
!> See also: [[mfi_pttrs]], [[f77_pttrs]].
!> Solves the tridiagonal system \( A X = B \) using the factors from
!> [[mfi_pttrf]]. `d` is real for all types, `e` real (s/d) or complex
!> (c/z). For complex types `uplo` (default `'U'`) selects the factor form.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (short `e` or `b`).
pure subroutine mfi_dpttrs(d, e, b, info)
    real(REAL64), intent(in) :: d(:)
    real(REAL64), intent(in) :: e(:)
    real(REAL64), intent(inout) :: b(:,:)
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (size(e) < max(0,n-1) .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else
        call f77_pttrs(n, nrhs, d, e, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pttrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pttrs:f77_pttrs]].
!> See also: [[mfi_pttrs]], [[f77_pttrs]].
!> Solves the tridiagonal system \( A X = B \) using the factors from
!> [[mfi_pttrf]]. `d` is real for all types, `e` real (s/d) or complex
!> (c/z). For complex types `uplo` (default `'U'`) selects the factor form.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (short `e` or `b`).
pure subroutine mfi_cpttrs(d, e, b, uplo, info)
    real(REAL32), intent(in) :: d(:)
    complex(REAL32), intent(in) :: e(:)
    complex(REAL32), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (size(e) < max(0,n-1) .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else
        call f77_pttrs(local_uplo, n, nrhs, d, e, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pttrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_pttrs:f77_pttrs]].
!> See also: [[mfi_pttrs]], [[f77_pttrs]].
!> Solves the tridiagonal system \( A X = B \) using the factors from
!> [[mfi_pttrf]]. `d` is real for all types, `e` real (s/d) or complex
!> (c/z). For complex types `uplo` (default `'U'`) selects the factor form.
!>
!> `info` follows the LAPACK convention; MFI's own error is `-1001`
!> (short `e` or `b`).
pure subroutine mfi_zpttrs(d, e, b, uplo, info)
    real(REAL64), intent(in) :: d(:)
    complex(REAL64), intent(in) :: e(:)
    complex(REAL64), intent(inout) :: b(:,:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, ldb
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    n = size(d)
    nrhs = size(b,2)
    ldb = max(1,size(b,1))
    if (size(e) < max(0,n-1) .or. size(b,1) < max(1,n)) then
        local_info = -1001
    else
        call f77_pttrs(local_uplo, n, nrhs, d, e, b, ldb, local_info)
    end if
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_pttrs', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sysv:f77_sysv]].
!> See also: [[mfi_sysv]], [[f77_sysv]].
!> Solves the linear system \( A X = B \) for a symmetric indefinite matrix A.
pure subroutine mfi_ssysv(a, b, ipiv, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    real(REAL32), pointer :: work(:)
    real(REAL32) :: s_work(1)
    local_ipiv => null()
    work => null()
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (size(b,1) < max(1,n)) then
        local_info = -1001
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_sysv(local_uplo,n,nrhs,a,lda,local_ipiv,b,ldb,s_work,lwork,local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_sysv(local_uplo,n,nrhs,a,lda,local_ipiv,b,ldb,work,lwork,local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sysv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sysv:f77_sysv]].
!> See also: [[mfi_sysv]], [[f77_sysv]].
!> Solves the linear system \( A X = B \) for a symmetric indefinite matrix A.
pure subroutine mfi_dsysv(a, b, ipiv, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    real(REAL64), pointer :: work(:)
    real(REAL64) :: s_work(1)
    local_ipiv => null()
    work => null()
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (size(b,1) < max(1,n)) then
        local_info = -1001
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_sysv(local_uplo,n,nrhs,a,lda,local_ipiv,b,ldb,s_work,lwork,local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_sysv(local_uplo,n,nrhs,a,lda,local_ipiv,b,ldb,work,lwork,local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sysv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sysv:f77_sysv]].
!> See also: [[mfi_sysv]], [[f77_sysv]].
!> Solves the linear system \( A X = B \) for a symmetric indefinite matrix A.
pure subroutine mfi_csysv(a, b, ipiv, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    complex(REAL32), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    complex(REAL32), pointer :: work(:)
    complex(REAL32) :: s_work(1)
    local_ipiv => null()
    work => null()
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (size(b,1) < max(1,n)) then
        local_info = -1001
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_sysv(local_uplo,n,nrhs,a,lda,local_ipiv,b,ldb,s_work,lwork,local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_sysv(local_uplo,n,nrhs,a,lda,local_ipiv,b,ldb,work,lwork,local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sysv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sysv:f77_sysv]].
!> See also: [[mfi_sysv]], [[f77_sysv]].
!> Solves the linear system \( A X = B \) for a symmetric indefinite matrix A.
pure subroutine mfi_zsysv(a, b, ipiv, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    complex(REAL64), intent(inout) :: b(:,:)
    integer, intent(out), optional, target :: ipiv(:)
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, nrhs, lda, ldb, lwork, allocation_status, deallocation_status
    integer, pointer :: local_ipiv(:)
    complex(REAL64), pointer :: work(:)
    complex(REAL64) :: s_work(1)
    local_ipiv => null()
    work => null()
    lda = max(1,size(a,1))
    ldb = max(1,size(b,1))
    n = size(a,2)
    nrhs = size(b,2)
    if (present(ipiv)) then
        if (size(ipiv) < n) then
            local_info = -1001
            goto 404
        end if
        local_ipiv => ipiv
    else
        allocate(local_ipiv(n), stat=allocation_status)
        if (allocation_status /= 0) then
            local_info = -1000
            goto 404
        end if
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (size(b,1) < max(1,n)) then
        local_info = -1001
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_sysv(local_uplo,n,nrhs,a,lda,local_ipiv,b,ldb,s_work,lwork,local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_sysv(local_uplo,n,nrhs,a,lda,local_ipiv,b,ldb,work,lwork,local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (.not. present(ipiv) .and. associated(local_ipiv)) &
        deallocate(local_ipiv, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info <= -1000) then
        call mfi_error('f77_sysv', local_info)
    end if
end subroutine
!> Modern interface for [[f77_stev:f77_stev]].
!> See also: [[mfi_stev]], [[f77_stev]].
!> Computes all eigenvalues and, optionally, eigenvectors of a real
!> symmetric tridiagonal matrix.
pure subroutine mfi_sstev(d, e, z, jobz, info)
    real(REAL32), intent(inout) :: d(:)
    real(REAL32), intent(inout) :: e(:)
    real(REAL32), intent(out), optional :: z(:,:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    integer, intent(out), optional :: info
    integer :: local_info
    real(REAL32), allocatable :: work(:)
    real(REAL32) :: s_z(1,1)
    integer :: n, ldz, allocation_status, deallocation_status
    n = size(d)
    if (size(e) < max(0,n-1)) then
        local_info = -1001
        goto 404
    end if
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (index('NnVv', local_jobz) == 0) then
        local_info = -1001
        goto 404
    end if
    if (local_jobz == 'V' .or. local_jobz == 'v') then
        allocate(work(max(1,2*n-2)), stat=allocation_status)
    else
        allocate(work(1), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    if (present(z)) then
        if ((local_jobz == 'V' .or. local_jobz == 'v') .and. n > 0 .and. &
            (size(z,1) < max(1,n) .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
        ldz = max(1,size(z,1))
        call f77_stev(local_jobz, n, d, e, z, ldz, work, local_info)
    else if (n > 0 .and. (local_jobz == 'V' .or. local_jobz == 'v')) then
        local_info = -1001
    else
        call f77_stev(local_jobz, n, d, e, s_z, 1, work, local_info)
    end if

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info /= 0) then
        call mfi_error('f77_stev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_stev:f77_stev]].
!> See also: [[mfi_stev]], [[f77_stev]].
!> Computes all eigenvalues and, optionally, eigenvectors of a real
!> symmetric tridiagonal matrix.
pure subroutine mfi_dstev(d, e, z, jobz, info)
    real(REAL64), intent(inout) :: d(:)
    real(REAL64), intent(inout) :: e(:)
    real(REAL64), intent(out), optional :: z(:,:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    integer, intent(out), optional :: info
    integer :: local_info
    real(REAL64), allocatable :: work(:)
    real(REAL64) :: s_z(1,1)
    integer :: n, ldz, allocation_status, deallocation_status
    n = size(d)
    if (size(e) < max(0,n-1)) then
        local_info = -1001
        goto 404
    end if
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (index('NnVv', local_jobz) == 0) then
        local_info = -1001
        goto 404
    end if
    if (local_jobz == 'V' .or. local_jobz == 'v') then
        allocate(work(max(1,2*n-2)), stat=allocation_status)
    else
        allocate(work(1), stat=allocation_status)
    end if
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    if (present(z)) then
        if ((local_jobz == 'V' .or. local_jobz == 'v') .and. n > 0 .and. &
            (size(z,1) < max(1,n) .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
        ldz = max(1,size(z,1))
        call f77_stev(local_jobz, n, d, e, z, ldz, work, local_info)
    else if (n > 0 .and. (local_jobz == 'V' .or. local_jobz == 'v')) then
        local_info = -1001
    else
        call f77_stev(local_jobz, n, d, e, s_z, 1, work, local_info)
    end if

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info /= 0) then
        call mfi_error('f77_stev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_syev:f77_syev]].
!> See also: [[mfi_syev]], [[f77_syev]].
!> Computes all eigenvalues and, optionally, eigenvectors of a
!> symmetric/Hermitian matrix.
pure subroutine mfi_ssyev(a, w, jobz, uplo, info)
    integer, parameter :: wp = REAL32
    real(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out) :: w(:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    real(REAL32), pointer :: work(:)
    real(REAL32), pointer :: rwork(:)
    real(REAL32) :: s_work(1)
    work => null()
    rwork => null()
    lda = max(1,size(a,1))
    n = size(a,2)
    if (size(w) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('NnVv', local_jobz) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_syev(local_jobz, local_uplo, n, a, lda, w, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_syev(local_jobz, local_uplo, n, a, lda, w, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info /= 0) then
        call mfi_error('f77_syev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_syev:f77_syev]].
!> See also: [[mfi_syev]], [[f77_syev]].
!> Computes all eigenvalues and, optionally, eigenvectors of a
!> symmetric/Hermitian matrix.
pure subroutine mfi_dsyev(a, w, jobz, uplo, info)
    integer, parameter :: wp = REAL64
    real(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out) :: w(:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    real(REAL64), pointer :: work(:)
    real(REAL64), pointer :: rwork(:)
    real(REAL64) :: s_work(1)
    work => null()
    rwork => null()
    lda = max(1,size(a,1))
    n = size(a,2)
    if (size(w) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('NnVv', local_jobz) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_syev(local_jobz, local_uplo, n, a, lda, w, s_work, lwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_syev(local_jobz, local_uplo, n, a, lda, w, work, lwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info /= 0) then
        call mfi_error('f77_syev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_heev:f77_heev]].
!> See also: [[mfi_heev]], [[f77_heev]].
!> Computes all eigenvalues and, optionally, eigenvectors of a
!> symmetric/Hermitian matrix.
pure subroutine mfi_cheev(a, w, jobz, uplo, info)
    integer, parameter :: wp = REAL32
    complex(REAL32), intent(inout) :: a(:,:)
    real(REAL32), intent(out) :: w(:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    complex(REAL32), pointer :: work(:)
    real(REAL32), pointer :: rwork(:)
    complex(REAL32) :: s_work(1)
    work => null()
    rwork => null()
    lda = max(1,size(a,1))
    n = size(a,2)
    if (size(w) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('NnVv', local_jobz) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    allocate(rwork(max(1,3*n-2)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_heev(local_jobz, local_uplo, n, a, lda, w, s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_heev(local_jobz, local_uplo, n, a, lda, w, work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info /= 0) then
        call mfi_error('f77_heev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_heev:f77_heev]].
!> See also: [[mfi_heev]], [[f77_heev]].
!> Computes all eigenvalues and, optionally, eigenvectors of a
!> symmetric/Hermitian matrix.
pure subroutine mfi_zheev(a, w, jobz, uplo, info)
    integer, parameter :: wp = REAL64
    complex(REAL64), intent(inout) :: a(:,:)
    real(REAL64), intent(out) :: w(:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, lda, lwork, allocation_status, deallocation_status
    complex(REAL64), pointer :: work(:)
    real(REAL64), pointer :: rwork(:)
    complex(REAL64) :: s_work(1)
    work => null()
    rwork => null()
    lda = max(1,size(a,1))
    n = size(a,2)
    if (size(w) < n) then
        local_info = -1001
        goto 404
    end if
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('NnVv', local_jobz) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    allocate(rwork(max(1,3*n-2)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if

    ! Retrieve work array size
    lwork = -1
    call f77_heev(local_jobz, local_uplo, n, a, lda, w, s_work, lwork, rwork, local_info)
    if (local_info /= 0) goto 404

    lwork = max(1, int(real(s_work(1), wp)))
    allocate(work(lwork), stat=allocation_status)
    if (allocation_status == 0) then
        call f77_heev(local_jobz, local_uplo, n, a, lda, w, work, lwork, rwork, local_info)
    else
        local_info = -1000
    end if

    ! Error handling
 404 continue
    if (associated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info /= 0) then
        call mfi_error('f77_heev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sbev:f77_sbev]].
!> See also: [[mfi_sbev]], [[f77_sbev]].
!> Computes all eigenvalues and, optionally, eigenvectors of a
!> symmetric/Hermitian band matrix.
pure subroutine mfi_ssbev(ab, w, z, jobz, uplo, info)
    real(REAL32), intent(inout) :: ab(:,:)
    real(REAL32), intent(out) :: w(:)
    real(REAL32), intent(out), optional :: z(:,:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab, ldz, allocation_status, deallocation_status
    real(REAL32), allocatable :: work(:)
    real(REAL32), pointer :: rwork(:)
    real(REAL32) :: s_z(1,1)
    rwork => null()
    n = size(ab,2)
    if (size(w) < n) then
        local_info = -1001
        goto 404
    end if
    kd = size(ab,1) - 1
    ldab = max(1,size(ab,1))
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('NnVv', local_jobz) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (present(z)) then
        if ((local_jobz == 'V' .or. local_jobz == 'v') .and. n > 0 .and. &
            (size(z,1) < max(1,n) .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
    else if (n > 0 .and. (local_jobz == 'V' .or. local_jobz == 'v')) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    allocate(work(max(1,2*n,3*n-2)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    if (present(z)) then
        ldz = max(1,size(z,1))
        call f77_sbev(local_jobz, local_uplo, n, kd, ab, ldab, w, z, ldz, work, local_info)
    else
        call f77_sbev(local_jobz, local_uplo, n, kd, ab, ldab, w, s_z, 1, work, local_info)
    end if

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info /= 0) then
        call mfi_error('f77_sbev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_sbev:f77_sbev]].
!> See also: [[mfi_sbev]], [[f77_sbev]].
!> Computes all eigenvalues and, optionally, eigenvectors of a
!> symmetric/Hermitian band matrix.
pure subroutine mfi_dsbev(ab, w, z, jobz, uplo, info)
    real(REAL64), intent(inout) :: ab(:,:)
    real(REAL64), intent(out) :: w(:)
    real(REAL64), intent(out), optional :: z(:,:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab, ldz, allocation_status, deallocation_status
    real(REAL64), allocatable :: work(:)
    real(REAL64), pointer :: rwork(:)
    real(REAL64) :: s_z(1,1)
    rwork => null()
    n = size(ab,2)
    if (size(w) < n) then
        local_info = -1001
        goto 404
    end if
    kd = size(ab,1) - 1
    ldab = max(1,size(ab,1))
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('NnVv', local_jobz) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (present(z)) then
        if ((local_jobz == 'V' .or. local_jobz == 'v') .and. n > 0 .and. &
            (size(z,1) < max(1,n) .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
    else if (n > 0 .and. (local_jobz == 'V' .or. local_jobz == 'v')) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    allocate(work(max(1,2*n,3*n-2)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    if (present(z)) then
        ldz = max(1,size(z,1))
        call f77_sbev(local_jobz, local_uplo, n, kd, ab, ldab, w, z, ldz, work, local_info)
    else
        call f77_sbev(local_jobz, local_uplo, n, kd, ab, ldab, w, s_z, 1, work, local_info)
    end if

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info /= 0) then
        call mfi_error('f77_sbev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hbev:f77_hbev]].
!> See also: [[mfi_hbev]], [[f77_hbev]].
!> Computes all eigenvalues and, optionally, eigenvectors of a
!> symmetric/Hermitian band matrix.
pure subroutine mfi_chbev(ab, w, z, jobz, uplo, info)
    complex(REAL32), intent(inout) :: ab(:,:)
    real(REAL32), intent(out) :: w(:)
    complex(REAL32), intent(out), optional :: z(:,:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab, ldz, allocation_status, deallocation_status
    complex(REAL32), allocatable :: work(:)
    real(REAL32), pointer :: rwork(:)
    complex(REAL32) :: s_z(1,1)
    rwork => null()
    n = size(ab,2)
    if (size(w) < n) then
        local_info = -1001
        goto 404
    end if
    kd = size(ab,1) - 1
    ldab = max(1,size(ab,1))
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('NnVv', local_jobz) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (present(z)) then
        if ((local_jobz == 'V' .or. local_jobz == 'v') .and. n > 0 .and. &
            (size(z,1) < max(1,n) .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
    else if (n > 0 .and. (local_jobz == 'V' .or. local_jobz == 'v')) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    allocate(work(max(1,2*n,3*n-2)), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(rwork(max(1,3*n-2)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    if (present(z)) then
        ldz = max(1,size(z,1))
        call f77_hbev(local_jobz, local_uplo, n, kd, ab, ldab, w, z, ldz, work, rwork, local_info)
    else
        call f77_hbev(local_jobz, local_uplo, n, kd, ab, ldab, w, s_z, 1, work, rwork, local_info)
    end if

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info /= 0) then
        call mfi_error('f77_hbev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hbev:f77_hbev]].
!> See also: [[mfi_hbev]], [[f77_hbev]].
!> Computes all eigenvalues and, optionally, eigenvectors of a
!> symmetric/Hermitian band matrix.
pure subroutine mfi_zhbev(ab, w, z, jobz, uplo, info)
    complex(REAL64), intent(inout) :: ab(:,:)
    real(REAL64), intent(out) :: w(:)
    complex(REAL64), intent(out), optional :: z(:,:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, kd, ldab, ldz, allocation_status, deallocation_status
    complex(REAL64), allocatable :: work(:)
    real(REAL64), pointer :: rwork(:)
    complex(REAL64) :: s_z(1,1)
    rwork => null()
    n = size(ab,2)
    if (size(w) < n) then
        local_info = -1001
        goto 404
    end if
    kd = size(ab,1) - 1
    ldab = max(1,size(ab,1))
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('NnVv', local_jobz) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (present(z)) then
        if ((local_jobz == 'V' .or. local_jobz == 'v') .and. n > 0 .and. &
            (size(z,1) < max(1,n) .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
    else if (n > 0 .and. (local_jobz == 'V' .or. local_jobz == 'v')) then
        local_info = -1001
        goto 404
    end if
    if (n == 0) then
        local_info = 0
        goto 404
    end if
    allocate(work(max(1,2*n,3*n-2)), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(rwork(max(1,3*n-2)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    if (present(z)) then
        ldz = max(1,size(z,1))
        call f77_hbev(local_jobz, local_uplo, n, kd, ab, ldab, w, z, ldz, work, rwork, local_info)
    else
        call f77_hbev(local_jobz, local_uplo, n, kd, ab, ldab, w, s_z, 1, work, rwork, local_info)
    end if

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info /= 0) then
        call mfi_error('f77_hbev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_spev:f77_spev]].
!> See also: [[mfi_spev]], [[f77_spev]].
!> Computes all eigenvalues and, optionally, eigenvectors of a
!> symmetric/Hermitian matrix in packed storage. The problem size is
!> taken from the size of W.
pure subroutine mfi_sspev(ap, w, z, jobz, uplo, info)
    real(REAL32), intent(inout) :: ap(:)
    real(REAL32), intent(out) :: w(:)
    real(REAL32), intent(out), optional :: z(:,:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldz, allocation_status, deallocation_status
    real(REAL32), allocatable :: work(:)
    real(REAL32), pointer :: rwork(:)
    real(REAL32) :: s_z(1,1)
    rwork => null()
    n = size(w)
    if (int(size(ap),int64) < int(n,int64)*(int(n,int64)+1)/2) then
        local_info = -1001
        goto 404
    end if
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('NnVv', local_jobz) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (present(z)) then
        if ((local_jobz == 'V' .or. local_jobz == 'v') .and. n > 0 .and. &
            (size(z,1) < max(1,n) .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
    else if (n > 0 .and. (local_jobz == 'V' .or. local_jobz == 'v')) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,3*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    if (present(z)) then
        ldz = max(1,size(z,1))
        call f77_spev(local_jobz, local_uplo, n, ap, w, z, ldz, work, local_info)
    else
        call f77_spev(local_jobz, local_uplo, n, ap, w, s_z, 1, work, local_info)
    end if

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info /= 0) then
        call mfi_error('f77_spev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_spev:f77_spev]].
!> See also: [[mfi_spev]], [[f77_spev]].
!> Computes all eigenvalues and, optionally, eigenvectors of a
!> symmetric/Hermitian matrix in packed storage. The problem size is
!> taken from the size of W.
pure subroutine mfi_dspev(ap, w, z, jobz, uplo, info)
    real(REAL64), intent(inout) :: ap(:)
    real(REAL64), intent(out) :: w(:)
    real(REAL64), intent(out), optional :: z(:,:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldz, allocation_status, deallocation_status
    real(REAL64), allocatable :: work(:)
    real(REAL64), pointer :: rwork(:)
    real(REAL64) :: s_z(1,1)
    rwork => null()
    n = size(w)
    if (int(size(ap),int64) < int(n,int64)*(int(n,int64)+1)/2) then
        local_info = -1001
        goto 404
    end if
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('NnVv', local_jobz) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (present(z)) then
        if ((local_jobz == 'V' .or. local_jobz == 'v') .and. n > 0 .and. &
            (size(z,1) < max(1,n) .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
    else if (n > 0 .and. (local_jobz == 'V' .or. local_jobz == 'v')) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,3*n)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    if (present(z)) then
        ldz = max(1,size(z,1))
        call f77_spev(local_jobz, local_uplo, n, ap, w, z, ldz, work, local_info)
    else
        call f77_spev(local_jobz, local_uplo, n, ap, w, s_z, 1, work, local_info)
    end if

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info /= 0) then
        call mfi_error('f77_spev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hpev:f77_hpev]].
!> See also: [[mfi_hpev]], [[f77_hpev]].
!> Computes all eigenvalues and, optionally, eigenvectors of a
!> symmetric/Hermitian matrix in packed storage. The problem size is
!> taken from the size of W.
pure subroutine mfi_chpev(ap, w, z, jobz, uplo, info)
    complex(REAL32), intent(inout) :: ap(:)
    real(REAL32), intent(out) :: w(:)
    complex(REAL32), intent(out), optional :: z(:,:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldz, allocation_status, deallocation_status
    complex(REAL32), allocatable :: work(:)
    real(REAL32), pointer :: rwork(:)
    complex(REAL32) :: s_z(1,1)
    rwork => null()
    n = size(w)
    if (int(size(ap),int64) < int(n,int64)*(int(n,int64)+1)/2) then
        local_info = -1001
        goto 404
    end if
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('NnVv', local_jobz) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (present(z)) then
        if ((local_jobz == 'V' .or. local_jobz == 'v') .and. n > 0 .and. &
            (size(z,1) < max(1,n) .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
    else if (n > 0 .and. (local_jobz == 'V' .or. local_jobz == 'v')) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,3*n)), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(rwork(max(1,3*n-2)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    if (present(z)) then
        ldz = max(1,size(z,1))
        call f77_hpev(local_jobz, local_uplo, n, ap, w, z, ldz, work, rwork, local_info)
    else
        call f77_hpev(local_jobz, local_uplo, n, ap, w, s_z, 1, work, rwork, local_info)
    end if

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info /= 0) then
        call mfi_error('f77_hpev', local_info)
    end if
end subroutine
!> Modern interface for [[f77_hpev:f77_hpev]].
!> See also: [[mfi_hpev]], [[f77_hpev]].
!> Computes all eigenvalues and, optionally, eigenvectors of a
!> symmetric/Hermitian matrix in packed storage. The problem size is
!> taken from the size of W.
pure subroutine mfi_zhpev(ap, w, z, jobz, uplo, info)
    complex(REAL64), intent(inout) :: ap(:)
    real(REAL64), intent(out) :: w(:)
    complex(REAL64), intent(out), optional :: z(:,:)
    character, intent(in), optional :: jobz
    character :: local_jobz
    character, intent(in), optional :: uplo
    character :: local_uplo
    integer, intent(out), optional :: info
    integer :: local_info
    integer :: n, ldz, allocation_status, deallocation_status
    complex(REAL64), allocatable :: work(:)
    real(REAL64), pointer :: rwork(:)
    complex(REAL64) :: s_z(1,1)
    rwork => null()
    n = size(w)
    if (int(size(ap),int64) < int(n,int64)*(int(n,int64)+1)/2) then
        local_info = -1001
        goto 404
    end if
    if (present(jobz)) then
        local_jobz = jobz
    else
        local_jobz = 'N'
    end if
    if (present(uplo)) then
        local_uplo = uplo
    else
        local_uplo = 'U'
    end if
    if (index('NnVv', local_jobz) == 0 .or. index('UuLl', local_uplo) == 0) then
        local_info = -1001
        goto 404
    end if
    if (present(z)) then
        if ((local_jobz == 'V' .or. local_jobz == 'v') .and. n > 0 .and. &
            (size(z,1) < max(1,n) .or. size(z,2) < n)) then
            local_info = -1001
            goto 404
        end if
    else if (n > 0 .and. (local_jobz == 'V' .or. local_jobz == 'v')) then
        local_info = -1001
        goto 404
    end if
    allocate(work(max(1,3*n)), stat=allocation_status)
    if (allocation_status == 0) &
        allocate(rwork(max(1,3*n-2)), stat=allocation_status)
    if (allocation_status /= 0) then
        local_info = -1000
        goto 404
    end if
    if (present(z)) then
        ldz = max(1,size(z,1))
        call f77_hpev(local_jobz, local_uplo, n, ap, w, z, ldz, work, rwork, local_info)
    else
        call f77_hpev(local_jobz, local_uplo, n, ap, w, s_z, 1, work, rwork, local_info)
    end if

    ! Error handling
 404 continue
    if (allocated(work)) deallocate(work, stat=deallocation_status)
    if (associated(rwork)) deallocate(rwork, stat=deallocation_status)
    if (present(info)) then
        info = local_info
    else if (local_info /= 0) then
        call mfi_error('f77_hpev', local_info)
    end if
end subroutine

    pure subroutine mfi_error(name, info)
        character(*), intent(in) :: name
        integer, intent(in) :: info
        call f77_xerbla(name, abs(info))
    end subroutine

end module
