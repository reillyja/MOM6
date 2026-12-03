! Private, read-only shelf-front instrumentation. Default off.
module MOM_shelf_front_audit
use iso_fortran_env, only: int64
use netcdf
use MOM_grid, only: ocean_grid_type
use MOM_verticalGrid, only: verticalGrid_type
use MOM_unit_scaling, only: unit_scale_type
use MOM_variables, only: thermo_var_ptrs
use MOM_EOS, only: calculate_density_elem
use MOM_file_parser, only: get_param, param_file_type
use MOM_restart, only: MOM_restart_CS, register_restart_field
use MOM_time_manager, only: time_type, time_to_real, set_date
use MOM_coms, only: PE_here, root_PE, sum_across_PEs, max_across_PEs
use MOM_error_handler, only: MOM_error, MOM_mesg, FATAL
implicit none
private
public :: front_configure, front_register, front_begin, front_end, front_state, front_limit
public :: front_put, front_put2, front_enabled, front_context, front_cor_terms, front_finish
integer, parameter :: NF=160, STR=64
logical, save :: front_enabled=.false., active=.false., allocated_ring=.false.
integer, save :: np=0,nz=0,ns=0,head=0,names_used=0,summary_unit=-1,hour_id=-1,cap_id=-1,cap_rec=0,hour_rec=0
integer, save :: recurrence_min_day=4620
integer, allocatable, save :: pi(:),pj(:)
real, allocatable, save :: ring(:,:,:,:),times(:),intervals(:),field_dt(:,:),field_fraction(:,:)
real, save :: now_s=0.,dt_s=0.,local_max(6)=0.,context_dt=0.,context_fraction=0.
real, save :: capture_count=0.,seen_speed=0.,seen_cfl=0.,capture_until=-1.,last_trigger=-1.
real, save :: last_cap_written=-1.,bytes_global=0.
character(len=STR), save :: names(NF)='',units(NF)='',context_name='unknown'
character(len=32), save :: selected_mode='off',capture_policy='triggers'
real, save :: scheduled_days(3)=-1.,arg_x(6)=0.,arg_y(6)=0.,arg_dt(6)=0.
integer, save :: arg_k(6)=0,extrema_unit=-1
character(len=16), save :: arg_stage(6)='missing',arg_axis(6)='missing'

contains
subroutine check(status)
 integer,intent(in)::status
 if(status/=nf90_noerr) call MOM_error(FATAL,'SHELF_FRONT_AUDIT NetCDF: '//trim(nf90_strerror(status)))
end subroutine
subroutine front_configure(param_file)
 type(param_file_type),intent(in)::param_file
 call get_param(param_file,'MOM','SHELF_FRONT_AUDIT',selected_mode, &
   'Private read-only shelf-front audit: off or trace.',default='off')
 if(trim(selected_mode)/='off'.and.trim(selected_mode)/='trace') call MOM_error(FATAL,'Invalid SHELF_FRONT_AUDIT')
 front_enabled=trim(selected_mode)=='trace'
 call get_param(param_file,'MOM','SHELF_FRONT_AUDIT_RECURRENCE_MIN_DAY',recurrence_min_day, &
   'Earliest noleap day since 1900 for the third diagnostic capture.',default=4620)
 call get_param(param_file,'MOM','SHELF_FRONT_AUDIT_CAPTURE_POLICY',capture_policy, &
   'Diagnostic captures: triggers or scheduled absolute days since 1900.',default='triggers')
 if(trim(capture_policy)/='triggers'.and.trim(capture_policy)/='scheduled') &
   call MOM_error(FATAL,'Invalid shelf-front capture policy')
 call get_param(param_file,'MOM','SHELF_FRONT_AUDIT_CAPTURE_DAY1',scheduled_days(1), &
   'First scheduled capture centre, noleap days since 1900.',units='days',default=-1.0)
 call get_param(param_file,'MOM','SHELF_FRONT_AUDIT_CAPTURE_DAY2',scheduled_days(2), &
   'Second scheduled capture centre, noleap days since 1900.',units='days',default=-1.0)
 call get_param(param_file,'MOM','SHELF_FRONT_AUDIT_CAPTURE_DAY3',scheduled_days(3), &
   'Third scheduled capture centre, noleap days since 1900.',units='days',default=-1.0)
 if(trim(capture_policy)=='scheduled'.and.all(scheduled_days<0.)) &
   call MOM_error(FATAL,'Scheduled front audit needs an explicit capture day')
end subroutine
subroutine front_register(restart)
 type(MOM_restart_CS),pointer::restart
 if(.not.front_enabled)return
 call register_restart_field(capture_count,'front_audit_capture_count',.false.,restart,'Diagnostic captures','none')
 call register_restart_field(seen_speed,'front_audit_seen_speed',.false.,restart,'Diagnostic speed trigger','none')
 call register_restart_field(seen_cfl,'front_audit_seen_cfl',.false.,restart,'Diagnostic CFL trigger','none')
 call register_restart_field(capture_until,'front_audit_capture_until',.false.,restart,'Diagnostic capture end','s')
 call register_restart_field(last_trigger,'front_audit_last_trigger',.false.,restart,'Diagnostic last trigger','s')
end subroutine
subroutine front_begin(G,GV,US,Time,dt)
 type(ocean_grid_type),intent(in)::G
 type(verticalGrid_type),intent(in)::GV
 type(unit_scale_type),intent(in)::US
 type(time_type),intent(in)::Time
 real,intent(in)::dt
 integer::i,j,p
 real::local_bytes
 character(len=128)::filename,message
 if(.not.front_enabled)return
 if(active)call MOM_error(FATAL,'SHELF_FRONT_AUDIT duplicate begin')
 if(abs(US%T_to_s-1.)+abs(US%L_to_m-1.)+abs(GV%H_to_m-1.)>1.e-12) &
   call MOM_error(FATAL,'SHELF_FRONT_AUDIT currently qualifies SI Boussinesq runs only')
 now_s=time_to_real(Time)
dt_s=dt*US%T_to_s
local_max=0.
arg_k=0;arg_stage="missing";arg_axis="missing"
context_dt=dt_s
context_fraction=0.
 if(.not.allocated_ring)then
   np=0
nz=GV%ke
   do j=G%jsc,G%jec
do i=G%isc,G%iec
     if(G%geoLonT(i,j)>=620..and.G%geoLonT(i,j)<=660.)np=np+1
   enddo
enddo
   ns=ceiling(21600./dt_s)+2
   ! Scheduled windows stream one frame. No six-hour ring or additional
   ! scientific restart transformation is needed, including at DT150.
   if(trim(capture_policy)=='scheduled')then
     ns=1
     capture_count=0.;seen_speed=0.;seen_cfl=0.;capture_until=-1.;last_trigger=-1.
   endif
   local_bytes=real(np,kind(1.0))*real(nz+1)*NF*ns*8.
   bytes_global=local_bytes
call sum_across_PEs(bytes_global)
   if(local_bytes>512.*1024.**2.or.bytes_global>8.*1024.**3) &
     call MOM_error(FATAL,'SHELF_FRONT_AUDIT ring exceeds frozen memory bound')
   if(np>0)then
     allocate(pi(np),pj(np),ring(nz+1,np,NF,ns),times(ns),intervals(ns),field_dt(NF,ns),field_fraction(NF,ns))
     times=-huge(1.)
intervals=0.
field_dt=0.
field_fraction=0.
     p=0
     do j=G%jsc,G%jec
do i=G%isc,G%iec
       if(G%geoLonT(i,j)<620..or.G%geoLonT(i,j)>660.)cycle
       p=p+1
pi(p)=i
pj(p)=j
     enddo
enddo
     call open_output('front_hourly',hour_id,G,.true.)
     write(filename,'("front_extrema.pe",i6.6,".csv")')PE_here()
     open(newunit=extrema_unit,file=trim(filename),status='new',action='write')
     write(extrema_unit,'(a)')'time_start_s,metric_id,value,x_m,y_m,level_1based,axis,stage_dt_s,stage'

   endif
   if(PE_here()==root_PE())then
     open(newunit=summary_unit,file='front_summary.csv',status='new',action='write')
     write(summary_unit, &
  & '(a)')'time_start_s,time_end_s,dt_s,max_observed_speed_m_s,max_observed_CFL,max_observed_CFL_at_450_s,max_prelimiter_speed_m_s,max_prelimiter_CFL,max_prelimiter_CFL_at_450_s,captures,ring_bytes_global'
     write(message,'(a,es15.7)')'SHELF_FRONT_AUDIT global ring bytes=',bytes_global
     call MOM_mesg(message)
   endif
   allocated_ring=.true.
 endif
 if(np>0)then
   head=mod(head,ns)+1
ring(:,:,:,head)=nf90_fill_double
   times(head)=now_s
intervals(head)=dt_s
field_dt(:,head)=dt_s
field_fraction(:,head)=0.
 endif
 active=.true.
end subroutine
integer function channel(name,unit) result(id)
 character(len=*),intent(in)::name,unit
 integer::i
 do i=1,names_used
   if(trim(names(i))==trim(name))then
     id=i
     if(trim(units(i))/=trim(unit))call MOM_error(FATAL,'SHELF_FRONT_AUDIT field unit changed')
     return
   endif
 enddo
 if(names_used==NF)call MOM_error(FATAL,'SHELF_FRONT_AUDIT channel capacity exceeded')
 names_used=names_used+1
id=names_used
names(id)=name
units(id)=unit
end function
subroutine front_context(name,dt,fraction)
 character(len=*),intent(in)::name
 real,intent(in)::dt,fraction
 if(.not.active)return
 context_name=name
context_dt=dt
context_fraction=fraction
end subroutine
subroutine front_put(name,a,G,unit,dt,fraction)
 type(ocean_grid_type),intent(in)::G
 real,intent(in)::a(G%isd:,G%jsd:,:)
 character(len=*),intent(in)::name,unit
 real,optional,intent(in)::dt,fraction
 integer::p,k,id,di,dj
 if(.not.active.or.np==0)return
 id=channel(name,unit)
 di=0
dj=0
 if(len_trim(name)>2)then
   if(name(len_trim(name)-1:len_trim(name))=='_u')di=G%isd-G%IsdB
   if(name(len_trim(name)-1:len_trim(name))=='_v')dj=G%jsd-G%JsdB
 endif
 do p=1,np
do k=1,min(nz+1,size(a,3))
   ring(k,p,id,head)=a(pi(p)+di,pj(p)+dj,k)
 enddo
enddo
 field_dt(id,head)=context_dt
field_fraction(id,head)=context_fraction
 if(present(dt))field_dt(id,head)=dt
 if(present(fraction))field_fraction(id,head)=fraction
end subroutine
subroutine front_put2(name,a,G,unit,fraction)
 type(ocean_grid_type),intent(in)::G
 real,intent(in)::a(G%isd:,G%jsd:)
 character(len=*),intent(in)::name,unit
 real,optional,intent(in)::fraction
 integer::p,id
 if(.not.active.or.np==0)return
 id=channel(name,unit)
 do p=1,np
   ring(1,p,id,head)=a(pi(p),pj(p))
 enddo
 field_dt(id,head)=context_dt
field_fraction(id,head)=context_fraction
 if(present(fraction))field_fraction(id,head)=fraction
end subroutine
subroutine front_state(label,G,GV,US,h,u,v,tv)
 character(len=*),intent(in)::label
 type(ocean_grid_type),intent(in)::G
 type(verticalGrid_type),intent(in)::GV
 type(unit_scale_type),intent(in)::US
 real,intent(in)::h(G%isd:,G%jsd:,:),u(G%IsdB:,G%jsd:,:),v(G%isd:,G%JsdB:,:)
 type(thermo_var_ptrs),optional,intent(in)::tv
 integer::p,i,j,k,id
 real::hu,hv,cu,cv,pres,z,p_top
 if(.not.active)return
 call front_put(trim(label)//'_h',h,G,'m')
 call front_put(trim(label)//'_u',u,G,'m s-1')
 call front_put(trim(label)//'_v',v,G,'m s-1')
 do p=1,np
   i=pi(p)
j=pj(p)
   do k=1,nz
     if(h(i,j,k)+h(i+1,j,k)>3.e-11)then
       cu=abs(u(i,j,k))*dt_s*G%dy_Cu(i,j)*max(G%IareaT(i,j),G%IareaT(i+1,j))
       local_max(1)=max(local_max(1),abs(u(i,j,k)))
       local_max(2)=max(local_max(2),cu)
     endif
     if(h(i,j,k)+h(i,j+1,k)>3.e-11)then
       cv=abs(v(i,j,k))*dt_s*G%dx_Cv(i,j)*max(G%IareaT(i,j),G%IareaT(i,j+1))
       local_max(1)=max(local_max(1),abs(v(i,j,k)))
       local_max(2)=max(local_max(2),cv)
     endif
   enddo
 enddo
 local_max(3)=local_max(2)*450./dt_s
 if(.not.present(tv))return
 ! Thermodynamic profiles are captured at the entry, pre-ALE and end stages.
 if(trim(label)/='entry'.and.trim(label)/='preale'.and.trim(label)/='end')return
 if(associated(tv%T))call front_put(trim(label)//'_T',tv%T,G,'degC')
 if(associated(tv%S))call front_put(trim(label)//'_S',tv%S,G,'psu')
 if(associated(tv%p_surf))call front_put2(trim(label)//'_p_eos',tv%p_surf,G,'Pa')
 if(np==0)return
 id=channel(trim(label)//'_interfaces','m')
 field_dt(id,head)=context_dt;field_fraction(id,head)=context_fraction
 do p=1,np
   i=pi(p)
j=pj(p)
z=-G%bathyT(i,j)
   ring(nz+1,p,id,head)=z
   do k=nz,1,-1
     z=z+h(i,j,k)
ring(k,p,id,head)=z
   enddo
 enddo
 if(associated(tv%T).and.associated(tv%S).and.associated(tv%eqn_of_state))then
   id=channel(trim(label)//'_rho','kg m-3')
 field_dt(id,head)=context_dt;field_fraction(id,head)=context_fraction
   do p=1,np
     i=pi(p)
j=pj(p)
pres=0.
     if(associated(tv%p_surf))pres=tv%p_surf(i,j)
     do k=1,nz
       p_top=pres
pres=pres+GV%g_Earth*GV%H_to_RZ*h(i,j,k)
       ring(k,p,id,head)=calculate_density_elem(tv%eqn_of_state,tv%T(i,j,k),tv%S(i,j,k),.5*(pres+p_top))
     enddo
   enddo
 endif
end subroutine
subroutine front_cor_terms(G,CAu,CAv,KEu,KEv,RVu,RVv,Fu,Fv)
 type(ocean_grid_type),intent(in)::G
 real,intent(in)::CAu(G%isd:,G%jsd:,:),CAv(G%isd:,G%jsd:,:)
 real,intent(in)::KEu(G%isd:,G%jsd:,:),KEv(G%isd:,G%jsd:,:)
 real,intent(in)::RVu(G%isd:,G%jsd:,:),RVv(G%isd:,G%jsd:,:)
 real,intent(in)::Fu(G%isd:,G%jsd:,:),Fv(G%isd:,G%jsd:,:)
 if(.not.active)return
 call front_put(trim(context_name)//'_KE_u',KEu,G,'m s-2')
 call front_put(trim(context_name)//'_KE_v',KEv,G,'m s-2')
 call front_put(trim(context_name)//'_RV_u',RVu,G,'m s-2')
 call front_put(trim(context_name)//'_RV_v',RVv,G,'m s-2')
 call front_put(trim(context_name)//'_linear_bias_u',CAu-KEu-RVu,G,'m s-2')
 call front_put(trim(context_name)//'_linear_bias_v',CAv-KEv-RVv,G,'m s-2')
 call front_put(trim(context_name)//'_linear_u',Fu,G,'m s-2')
 call front_put(trim(context_name)//'_linear_v',Fv,G,'m s-2')
 ! linear_bias minus linear is the additional native bias, without
 ! changing the centered relative-vorticity diagnostic's definition.
 ! The residual includes linear Coriolis and the energy-dissipating bias;
 ! it must not be relabelled as pure f*u in the analysis.
end subroutine
subroutine open_output(prefix,id,G,hourly)
 character(len=*),intent(in)::prefix
 integer,intent(out)::id
 type(ocean_grid_type),intent(in)::G
 logical,intent(in)::hourly
 integer::dcol,dlev,dfield,dstr,dtime,var,p
 real,allocatable::xy(:,:)
 character(len=128)::filename
 write(filename,'(a,".pe",i6.6,".nc")')trim(prefix),PE_here()
 call check(nf90_create(trim(filename),ior(nf90_noclobber,nf90_netcdf4),id))
 call check(nf90_put_att(id,nf90_global,'schema','shelf-front-stage-v1'))
 call check(nf90_put_att(id,nf90_global,'mechanism_schema','shelf-front-mechanism-v1'))
 call check(nf90_put_att(id,nf90_global,'capture_policy',trim(capture_policy)))
 call check(nf90_put_att(id,nf90_global,'scheduled_days',scheduled_days))
 call check(nf90_put_att(id,nf90_global,'time_scope','Native step start and per-field stage fraction; 1900 replay origin preserved.'))

 call check(nf90_put_att(id,nf90_global,'missing_policy','Unobserved fields use NetCDF fill; never zero.'))
 call check(nf90_put_att(id,nf90_global,'velocity_location', &
  & 'u/v retain native staggered indices; coordinate arrays specify each face.'))
 call check(nf90_put_att(id,nf90_global,'coriolis_split', &
  & 'linear_bias includes native energy-dissipating bias; RV is native diagnostic.'))
 call check(nf90_def_dim(id,'column',np,dcol))
call check(nf90_def_dim(id,'level',nz+1,dlev))
 call check(nf90_def_dim(id,'field',NF,dfield))
call check(nf90_def_dim(id,'string',STR,dstr))
 call check(nf90_def_dim(id,'record',nf90_unlimited,dtime))
 call check(nf90_def_var(id,'field_names',nf90_char,[dstr,dfield],var))
 call check(nf90_def_var(id,'field_units',nf90_char,[dstr,dfield],var))
 call check(nf90_def_var(id,'time_start_s',nf90_double,[dtime],var))
 call check(nf90_put_att(id,var,'units','seconds since 0001-01-01 00:00:00'))
 call check(nf90_put_att(id,var,'calendar','noleap'))
 call check(nf90_def_var(id,'dt_s',nf90_double,[dtime],var))
 call check(nf90_def_var(id,'stage_dt_s',nf90_double,[dfield,dtime],var))
 call check(nf90_def_var(id,'stage_time_fraction',nf90_double,[dfield,dtime],var))
 call check(nf90_def_var(id,'values',nf90_double,[dlev,dcol,dfield,dtime],var, &
   deflate_level=1,shuffle=.true.,chunksizes=[nz+1,np,1,1]))
 call check(nf90_def_var(id,'x_h_m',nf90_double,[dcol],var))
call check(nf90_def_var(id,'y_h_m',nf90_double,[dcol],var))
 call check(nf90_def_var(id,'x_u_m',nf90_double,[dcol],var))
call check(nf90_def_var(id,'y_u_m',nf90_double,[dcol],var))
 call check(nf90_def_var(id,'x_v_m',nf90_double,[dcol],var))
call check(nf90_def_var(id,'y_v_m',nf90_double,[dcol],var))
 call check(nf90_def_var(id,'area_m2',nf90_double,[dcol],var))
 call check(nf90_enddef(id))
 allocate(xy(np,7))
 do p=1,np
   xy(p,:)=[G%geoLonT(pi(p),pj(p))*1000.,G%geoLatT(pi(p),pj(p))*1000., &
    G%geoLonCu(pi(p),pj(p))*1000.,G%geoLatCu(pi(p),pj(p))*1000., &
    G%geoLonCv(pi(p),pj(p))*1000.,G%geoLatCv(pi(p),pj(p))*1000.,G%areaT(pi(p),pj(p))]
 enddo
 call put_vector(id,'x_h_m',xy(:,1))
call put_vector(id,'y_h_m',xy(:,2))
 call put_vector(id,'x_u_m',xy(:,3))
call put_vector(id,'y_u_m',xy(:,4))
 call put_vector(id,'x_v_m',xy(:,5))
call put_vector(id,'y_v_m',xy(:,6))
call put_vector(id,'area_m2',xy(:,7))
end subroutine
subroutine put_vector(id,name,a)
 integer,intent(in)::id
 character(len=*),intent(in)::name
 real,intent(in)::a(:)
 integer::v
 call check(nf90_inq_varid(id,name,v))
call check(nf90_put_var(id,v,a))
end subroutine
subroutine write_frame(id,rec,slot,hourly)
 integer,intent(in)::id,rec,slot
 logical,intent(in)::hourly
 integer::v,ch
 real::stamp(1),delta(1)
 call check(nf90_inq_varid(id,'field_names',v))
call check(nf90_put_var(id,v,names))
 call check(nf90_inq_varid(id,'field_units',v))
call check(nf90_put_var(id,v,units))
 stamp(1)=times(slot)
delta(1)=intervals(slot)
 call check(nf90_inq_varid(id,'time_start_s',v))
call check(nf90_put_var(id,v,stamp,start=[rec],count=[1]))
 call check(nf90_inq_varid(id,'dt_s',v))
call check(nf90_put_var(id,v,delta,start=[rec],count=[1]))
 call check(nf90_inq_varid(id,'stage_dt_s',v))
 call check(nf90_put_var(id,v,field_dt(:,slot),start=[1,rec],count=[NF,1]))
 call check(nf90_inq_varid(id,'stage_time_fraction',v))
 call check(nf90_put_var(id,v,field_fraction(:,slot),start=[1,rec],count=[NF,1]))
 call check(nf90_inq_varid(id,'values',v))
 do ch=1,names_used
   if(hourly)then
     if(index(names(ch),'end_')/=1.and.index(names(ch),'grid_')/=1)cycle
   endif
   call check(nf90_put_var(id,v,ring(:,:,ch,slot),start=[1,1,ch,rec],count=[nz+1,np,1,1]))
 enddo
end subroutine
subroutine front_end(G)
 type(ocean_grid_type),intent(in)::G
 real::global_max(6),end_s
 integer::trigger,i,slot
 character(len=128)::prefix
 if(.not.front_enabled)return
 if(.not.active)call MOM_error(FATAL,'SHELF_FRONT_AUDIT end without begin')
 global_max=local_max
call max_across_PEs(global_max,6)
end_s=now_s+dt_s
 trigger=0
 if(global_max(4)>=1..and.seen_speed==0.)then
   trigger=1
seen_speed=1.
 endif
 if(global_max(5)>=.4.and.seen_cfl==0.)then
   trigger=2
seen_cfl=1.
 endif
 if(last_trigger>=0..and.now_s>=time_to_real(set_date(1900,1,1))+real(recurrence_min_day)*86400..and. &
   now_s-last_trigger>=30.*86400..and. &
   (global_max(4)>=1..or.global_max(5)>=.4))trigger=3
 if(trim(capture_policy)=='scheduled')then
   trigger=0
   do i=1,3
     if(scheduled_days(i)<0.)cycle
     if(now_s>=time_to_real(set_date(1900,1,1))+scheduled_days(i)*86400.-21600.-dt_s.and. &
        now_s<=time_to_real(set_date(1900,1,1))+scheduled_days(i)*86400.+21600.)then
       if(cap_id==-1.and.capture_count<real(i))trigger=i
     endif
   enddo
 endif
 if(trigger>0.and.capture_count<3..and.now_s>capture_until)then
   capture_count=capture_count+1.
last_trigger=now_s
capture_until=end_s+21600.
 if(trim(capture_policy)=='scheduled')then
   capture_count=real(trigger)
   capture_until=time_to_real(set_date(1900,1,1))+scheduled_days(trigger)*86400.+21600.
 endif
   if(np>0)then
     if(cap_id/=-1)call check(nf90_close(cap_id))
     write(prefix,'("front_capture",i1)')nint(capture_count)
     call open_output(trim(prefix),cap_id,G,.false.)
cap_rec=0
last_cap_written=-1.
     do i=1,ns
       slot=mod(head+i-1,ns)+1
       if(times(slot)<now_s-21600..or.times(slot)>now_s)cycle
       cap_rec=cap_rec+1
call write_frame(cap_id,cap_rec,slot,.false.)
     enddo
     last_cap_written=now_s
   endif
 endif
 if(np>0)then
   if(cap_id==-1.and.capture_until>=now_s)then
     write(prefix,'("front_capture",i1,"_continued")')nint(capture_count)
     call open_output(trim(prefix),cap_id,G,.false.)
cap_rec=0
last_cap_written=-1.
   endif
   if(cap_id/=-1)then
     if(now_s<=capture_until.and.now_s>last_cap_written)then
       cap_rec=cap_rec+1
call write_frame(cap_id,cap_rec,head,.false.)
last_cap_written=now_s
     endif
     if(end_s>capture_until)then
       call check(nf90_close(cap_id))
cap_id=-1
     endif
   endif
   if(abs(modulo(end_s,3600.))<.5)then
     hour_rec=hour_rec+1
call write_frame(hour_id,hour_rec,head,.true.)
call check(nf90_sync(hour_id))
   endif
 endif
 if(PE_here()==root_PE())then
   write(summary_unit,'(11(es24.16,:,","))')now_s,end_s,dt_s,global_max,capture_count,bytes_global
   if(abs(modulo(end_s,3600.))<.5)flush(summary_unit)
 endif
 if(np>0)then
   do i=4,6
     if(arg_k(i)==0)cycle
     write(extrema_unit,'(es24.16,",",i0,",",es24.16,2(",",es24.16),",",i0,",",a,",",es24.16,",",a)') &
       now_s,i,local_max(i),arg_x(i),arg_y(i),arg_k(i),trim(arg_axis(i)),arg_dt(i),trim(arg_stage(i))
   enddo
   if(abs(modulo(end_s,3600.))<.5)flush(extrema_unit)
 endif
 active=.false.
end subroutine
subroutine observe(which,value,G,i,j,k,axis,stage,actual_dt)
 integer,intent(in)::which,i,j,k
 real,intent(in)::value,actual_dt
 type(ocean_grid_type),intent(in)::G
 character(len=*),intent(in)::axis,stage
 if(value<=local_max(which))return
 local_max(which)=value
 arg_k(which)=k;arg_dt(which)=actual_dt;arg_axis(which)=axis;arg_stage(which)=stage
 if(axis=='u')then
   arg_x(which)=G%geoLonCu(i,j)*1000.;arg_y(which)=G%geoLatCu(i,j)*1000.
 else
   arg_x(which)=G%geoLonCv(i,j)*1000.;arg_y(which)=G%geoLatCv(i,j)*1000.
 endif
end subroutine
subroutine front_limit(G,GV,US,h,u,v,hu,hv,dt,post)
 type(ocean_grid_type),intent(in)::G
 type(verticalGrid_type),intent(in)::GV
 type(unit_scale_type),intent(in)::US
 real,intent(in)::h(G%isd:,G%jsd:,:),u(G%IsdB:,G%jsd:,:),v(G%isd:,G%JsdB:,:)
 real,intent(in)::hu(G%IsdB:,G%jsd:,:),hv(G%isd:,G%JsdB:,:),dt
 logical,intent(in)::post
 integer::p,i,j,k
 real::speed,cfl,donor
 character(len=16)::prefix,label
 if(.not.active)return
 prefix='clim'
 if(dt*US%T_to_s<dt_s-.001)prefix='plim'
 label=trim(prefix)//'_before'
 if(post)label=trim(prefix)//'_after'
 call front_put(trim(label)//'_u',u,G,'m s-1',dt=dt*US%T_to_s)
 call front_put(trim(label)//'_v',v,G,'m s-1',dt=dt*US%T_to_s)
 call front_put(trim(prefix)//'_h_u',hu,G,'m')
 call front_put(trim(prefix)//'_h_v',hv,G,'m')
 if(post)return
 do p=1,np
   i=pi(p);j=pj(p)
   do k=1,nz
     if(hu(i,j,k)>3.*GV%Angstrom_H)then
       donor=G%IareaT(i,j)
       if(u(i,j,k)<0.)donor=G%IareaT(i+1,j)
       speed=abs(u(i,j,k))*US%L_T_to_m_s
       cfl=abs(u(i,j,k))*dt*G%dy_Cu(i,j)*donor
       call observe(4,speed,G,i,j,k,'u',trim(prefix),dt*US%T_to_s)
       call observe(5,cfl,G,i,j,k,'u',trim(prefix),dt*US%T_to_s)
       call observe(6,cfl*450./(dt*US%T_to_s),G,i,j,k,'u',trim(prefix),dt*US%T_to_s)
     endif
     if(hv(i,j,k)>3.*GV%Angstrom_H)then
       donor=G%IareaT(i,j)
       if(v(i,j,k)<0.)donor=G%IareaT(i,j+1)
       speed=abs(v(i,j,k))*US%L_T_to_m_s
       cfl=abs(v(i,j,k))*dt*G%dx_Cv(i,j)*donor
       call observe(4,speed,G,i,j,k,'v',trim(prefix),dt*US%T_to_s)
       call observe(5,cfl,G,i,j,k,'v',trim(prefix),dt*US%T_to_s)
       call observe(6,cfl*450./(dt*US%T_to_s),G,i,j,k,'v',trim(prefix),dt*US%T_to_s)
     endif
   enddo
 enddo
end subroutine
subroutine front_finish()
 if(.not.front_enabled)return
 if(extrema_unit/=-1)close(extrema_unit)
 if(hour_id/=-1)call check(nf90_close(hour_id))
 if(cap_id/=-1)call check(nf90_close(cap_id))
 if(PE_here()==root_PE())close(summary_unit)
 hour_id=-1;cap_id=-1
end subroutine
end module MOM_shelf_front_audit
