! Computes regression-based age-elevation misfits for thermochronometers.
module age_elevation_misfit_module
  implicit none

contains

  ! Accumulates observed-versus-predicted age and elevation slope errors.
  subroutine calculate_age_elevation_misfit(nb_observation,nhe,nft,nheZ,nftZ,narK,narB,narM,narH, &
                                             aheoreg,hheoreg,aftoreg,hftoreg,aheZoreg,hheZoreg,aftZoreg,hftZoreg, &
                                             aarKoreg,harKoreg,aarBoreg,harBoreg,aarMoreg,harMoreg,aarHoreg,harHoreg, &
                                             ahepreg,aftpreg,aheZpreg,aftZpreg,aarKpreg,aarBpreg,aarMpreg,aarHpreg,hpreg, &
                                             misfit,misfit1,nmisfit1,misfitAHE,misfitAFT,misfitZHE,misfitZFT, &
                                             misfitKAR,misfitBAR,misfitMAR,misfitHAR)
    integer, intent(in) :: nb_observation,nhe,nft,nheZ,nftZ,narK,narB,narM,narH
    integer, intent(inout) :: nmisfit1
    real*4, contiguous, intent(in) :: aheoreg(:),hheoreg(:),aftoreg(:),hftoreg(:)
    real*4, contiguous, intent(in) :: aheZoreg(:),hheZoreg(:),aftZoreg(:),hftZoreg(:)
    real*4, contiguous, intent(in) :: aarKoreg(:),harKoreg(:),aarBoreg(:),harBoreg(:)
    real*4, contiguous, intent(in) :: aarMoreg(:),harMoreg(:),aarHoreg(:),harHoreg(:)
    real*4, contiguous, intent(in) :: ahepreg(:),aftpreg(:),aheZpreg(:),aftZpreg(:)
    real*4, contiguous, intent(in) :: aarKpreg(:),aarBpreg(:),aarMpreg(:),aarHpreg(:),hpreg(:)
    real*4, intent(inout) :: misfit,misfit1,misfitAHE,misfitAFT,misfitZHE,misfitZFT
    real*4, intent(inout) :: misfitKAR,misfitBAR,misfitMAR,misfitHAR
    real*4 :: aheom,hheom,heoi,heos,aftom,hftom,ftoi,ftos
    real*4 :: aheZom,hheZom,heZoi,heZos,aftZom,hftZom,ftZoi,ftZos
    real*4 :: aarKom,harKom,arKoi,arKos,aarBom,harBom,arBoi,arBos
    real*4 :: aarMom,harMom,arMoi,arMos,aarHom,harHom,arHoi,arHos
    real*4 :: ahepm,hhepm,hepi,heps,aftpm,hftpm,ftpi,ftps
    real*4 :: aheZpm,hheZpm,heZpi,heZps,aftZpm,hftZpm,ftZpi,ftZps
    real*4 :: aarKpm,harKpm,arKpi,arKps,aarBpm,harBpm,arBpi,arBps
    real*4 :: aarMpm,harMpm,arMpi,arMps,aarHpm,harHpm,arHpi,arHps
    integer, parameter :: sp = selected_real_kind(6)

    nmisfit1=0
    misfit1=0.
    if (nhe.gt.1) call regression(aheoreg,hheoreg,nhe,aheom,hheom,heoi,heos)
    if (nft.gt.1) call regression(aftoreg,hftoreg,nft,aftom,hftom,ftoi,ftos)
    if (nheZ.gt.1) call regression(aheZoreg,hheZoreg,nheZ,aheZom,hheZom,heZoi,heZos)
    if (nftZ.gt.1) call regression(aftZoreg,hftZoreg,nftZ,aftZom,hftZom,ftZoi,ftZos)
    if (narK.gt.1) call regression(aarKoreg,harKoreg,narK,aarKom,harKom,arKoi,arKos)
    if (narB.gt.1) call regression(aarBoreg,harBoreg,narB,aarBom,harBom,arBoi,arBos)
    if (narM.gt.1) call regression(aarMoreg,harMoreg,narM,aarMom,harMom,arMoi,arMos)
    if (narH.gt.1) call regression(aarHoreg,harHoreg,narH,aarHom,harHom,arHoi,arHos)
    if (nb_observation.gt.1) call regression(ahepreg,hpreg,nb_observation,ahepm,hhepm,hepi,heps)
    if (nb_observation.gt.1) call regression(aftpreg,hpreg,nb_observation,aftpm,hftpm,ftpi,ftps)
    if (nb_observation.gt.1) call regression(aheZpreg,hpreg,nb_observation,aheZpm,hheZpm,heZpi,heZps)
    if (nb_observation.gt.1) call regression(aftZpreg,hpreg,nb_observation,aftZpm,hftZpm,ftZpi,ftZps)
    if (nb_observation.gt.1) call regression(aarKpreg,hpreg,nb_observation,aarKpm,harKpm,arKpi,arKps)
    if (nb_observation.gt.1) call regression(aarBpreg,hpreg,nb_observation,aarBpm,harBpm,arBpi,arBps)
    if (nb_observation.gt.1) call regression(aarMpreg,hpreg,nb_observation,aarMpm,harMpm,arMpi,arMps)
    if (nb_observation.gt.1) call regression(aarHpreg,hpreg,nb_observation,aarHpm,harHpm,arHpi,arHps)
    misfit = 9999.d0
    if (nhe.gt.1) then
      misfitAHE = real(misfitAHE+(abs(heos-heps)**2/abs(heos)**2+abs(aheom-ahepm)**2/abs(aheom)**2), kind=sp)
      misfit1 = real(misfit1+(abs(heos-heps)**2/abs(heos)**2+abs(aheom-ahepm)**2/abs(aheom)**2), kind=sp)
      nmisfit1 = nmisfit1+2
    endif
    if (nft.gt.1) then
      misfitAFT = real(misfitAFT+(abs(ftos-ftps)**2/abs(ftos)**2+abs(aftom-aftpm)**2/abs(aftom)**2), kind=sp)
      misfit1 = real(misfit1+(abs(ftos-ftps)**2/abs(ftos)**2+abs(aftom-aftpm)**2/abs(aftom)**2), kind=sp)
      nmisfit1 = nmisfit1+2
    endif
    if (nheZ.gt.1) then
      misfitZHE = real(misfitZHE+(abs(heZos-heZps)**2/abs(heZos)**2+abs(aheZom-aheZpm)**2/abs(aheZom)**2), kind=sp)
      misfit1 = real(misfit1+(abs(heZos-heZps)**2/abs(heZos)**2+abs(aheZom-aheZpm)**2/abs(aheZom)**2), kind=sp)
      nmisfit1 = nmisfit1+2
    endif
    if (nftZ.gt.1) then
      misfitZFT = real(misfitZFT+(abs(ftZos-ftZps)**2/abs(ftZos)**2+abs(aftZom-aftZpm)**2/abs(aftZom)**2), kind=sp)
      misfit1 = real(misfit1+(abs(ftZos-ftZps)**2/abs(ftZos)**2+abs(aftZom-aftZpm)**2/abs(aftZom)**2), kind=sp)
      nmisfit1 = nmisfit1+2
    endif
    if (narK.gt.1) then
      misfitKAR = real(misfitKAR+(abs(arKos-arKps)**2/abs(arKos)**2+abs(aarKom-aarKpm)**2/abs(aarKom)**2), kind=sp)
      misfit1 = real(misfit1+(abs(arKos-arKps)**2/abs(arKos)**2+abs(aarKom-aarKpm)**2/abs(aarKom)**2), kind=sp)
      nmisfit1 = nmisfit1+2
    endif
    if (narB.gt.1) then
      misfitBAR = real(misfitBAR+(abs(arBos-arBps)**2/abs(arBos)**2+abs(aarBom-aarBpm)**2/abs(aarBom)**2), kind=sp)
      misfit1 = real(misfit1+(abs(arBos-arBps)**2/abs(arBos)**2+abs(aarBom-aarBpm)**2/abs(aarBom)**2), kind=sp)
      nmisfit1 = nmisfit1+2
    endif
    if (narM.gt.1) then
      misfitMAR = real(misfitMAR+(abs(arMos-arMps)**2/abs(arMos)**2+abs(aarMom-aarMpm)**2/abs(aarMom)**2), kind=sp)
      misfit1 = real(misfit1+(abs(arMos-arMps)**2/abs(arMos)**2+abs(aarMom-aarMpm)**2/abs(aarMom)**2), kind=sp)
      nmisfit1 = nmisfit1+2
    endif
    if (narH.gt.1) then
      misfitHAR = real(misfitHAR+(abs(arHos-arHps)**2/abs(arHos)**2+abs(aarHom-aarHpm)**2/abs(aarHom)**2), kind=sp)
      misfit1 = real(misfit1+(abs(arHos-arHps)**2/abs(arHos)**2+abs(aarHom-aarHpm)**2/abs(aarHom)**2), kind=sp)
      nmisfit1 = nmisfit1+2
    endif
  end subroutine calculate_age_elevation_misfit
end module age_elevation_misfit_module
