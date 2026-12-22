scalar CFLUse = -1;
scalar maxDeltaTFact = -1;
//scalar CoNum = 0.0;
//scalar meanCoNum = 0.0;
//const scalar maxCo = runTime.controlDict().lookupOrDefault("maxCo", 0.75);
scalar maxDeltaT = runTime.controlDict().lookupOrDefault("maxDeltaT", GREAT);
scalar dswmax = runTime.controlDict().lookupOrDefault("dswmax", 0.02);
double omega;

Uw.correctBoundaryConditions();
forAll(mesh.boundary(),patchi)
{
	if (isA< fixedValueFvPatchField<vector> >(Uw.boundaryField()[patchi]))
		{ phiw.boundaryFieldRef()[patchi] = Uw.boundaryField()[patchi] & mesh.Sf().boundaryField()[patchi]; }
}

if (flowType == 3) // unsaturated
{
    if (timeStepControl == "Picard")
    {
		
		// Au début du pas de temps (juste après while (runTime.loop())) :
	hp.storeOldTimes();
	sw.storeOldTimes();
	hp1 = hp;
	sw1 = sw;
	bool stepAccepted = false;
	scalar newDt = -1;
	
	while (!stepAccepted)
	{
		iterPicard = 0;resPicard = 1000.;scalar residu0 = 1000.;
		// Restauration de l'état initial du pas de temps (utile si on rejoue après échec)
		hp = hp1;
		sw = sw1;
		hp_tmp = hp1;
		sw_tmp = sw1;
		#include "flow/updateThetaFields.H"
		
		while (resPicard > tolPicard || iterPicard < 2)
		{
			iterPicard++;
			#include "flow/hpEqn.H"
			if (iterPicard>12) {omega=0.1;} else if (iterPicard>4) {omega=0.6;} else {omega=1.;}
			if (residu > residu0) 
			{hp = hp * 0.75 + hp_tmp * 0.25;}// hp.correctBoundaryConditions();}
			#include "flow/updateThetaFields.H"
			scalar resSw = gMax(mag(sw.primitiveField() - sw_tmp.primitiveField())) * 100.0;
			scalar resHp = gMax(mag(hp.primitiveField() - hp_tmp.primitiveField()));
			resPicard = max(resSw, resHp);
	   
			sw_tmp = sw;
			hp_tmp = hp;
			residu0 = residu;
			if (iterPicard >= maxIterPicard) {break;}
		}
		Info<<"Nb iteration Picard "<<iterPicard<<endl;
		if (iterPicard >= maxIterPicard && resPicard > tolPicard)
		{
			// ÉCHEC : on divise deltaT et on recommence ce même pas de temps !
			newDt = runTime.deltaTValue() * 0.2;
			if (newDt < minDeltaT)
			{
				FatalErrorInFunction 
					<< "Picard unconverged even with deltaT < minDeltaT (" << minDeltaT << ")" 
					<< exit(FatalError);
			}
			Info << "Picard non converged (20 iter).new deltaT = " << newDt << endl;
			runTime.setDeltaT(newDt); //rewnd = 1;// Met à jour deltaT immédiatement pour fvm::ddt !
		}
		else
		{
			stepAccepted = true;
			if (newDt>0) {stepTime = presentTime + newDt;}
			//Info<<"presentTime "<<presentTime<<" newDt "<<newDt<<" stepTime "<<stepTime;//ok at this step
		}
	}

	if (iterPicard <= nIterStability) {deltaTFact = 1.2;}
	newDeltaT = min(deltaTFact*runTime.deltaTValue(),maxDeltaT); //runTime.deltaTValue()
	if (newDt>0) {newDeltaT = newDt;}
	#include "flow/updateThetaFields.H"
    }
	
	else 
	{
		#include "flow/hpEqn.H"
		#include "flow/updateThetaFields.H"
		//Info<<"update done "<<endl;
		volScalarField::Internal dsw_tmp = mag(sw-sw.oldTime());
		dsw= gMax(dsw_tmp)/average(sw).value(); // cannot do directly linne aboe and that one
		//dswdTmax = dsw/runTime.deltaTValue();
		scalar ratio = dswmax/(dsw+SMALL); Info<<"dsw "<<dsw<<" dswmax "<<dswmax<<" ratio "<<ratio<<endl;
		/* //not realy able to rewind time
		if (ratio<0.5 && runTime.timeIndex()>2) {
			hp = hp.oldTime();
			Info<<"time "<<runTime.timeOutputValue()<<" dt "<<runTime.deltaTValue()<<" index "<<runTime.timeIndex()<<endl;
			runTime.setTime(runTime.timeOutputValue()-runTime.deltaTValue(),runTime.timeIndex());
			//deltaTFact = min(ratio,50.);//runTime.setDeltaT(runTime.deltaT()/min(ratio,50.));
			runTime.setDeltaT(min(max(min(ratio,50.)*runTime.deltaTValue(),1.2),maxDeltaT));
			}
		else {
		*/
			deltaTFact = max(min(ratio,1.2),0.1);
			newDeltaT = min(deltaTFact*runTime.deltaTValue(),maxDeltaT);
			//runTime.setTime(runTime.timeOutputValue()+runTime.deltaTValue(),runTime.timeIndex());
			//}
	//runTime.setDeltaT(min(max(deltaTFact*runTime.deltaTValue(),1),maxDeltaT));
    }
}

else if (flowType == 4) // 2 phase
{
   Info <<"in 2phase "<<endl;
	/*Ug.correctBoundaryConditions();
	forAll(mesh.boundary(),patchi)
	{
		if (isA< fixedValueFvPatchField<vector> >(Ug.boundaryField()[patchi]))
			{ phig.boundaryFieldRef()[patchi] = Ug.boundaryField()[patchi] & mesh.Sf().boundaryField()[patchi]; }
	} */
	//Info<<p<<endl;
    if (timeStepControl == "Picard")
    {
	Info<<"in picard "<<endl;
	iterPicard = 0; resPicard = 1000.;
	// this loop is imitated from Orgogozo Richards
	deltaTFact = 1.;
	p1 = p*1;
	while (resPicard > tolPicard)
		{
		iterPicard++;
		p_tmp = p;
		//Info<<" before p_tmp, p "<<endl;for (i=0;i<16;i++) {Info<<p_tmp[i]<<" "<<p[i]<<endl;} 
		#include "flow/pSEqn.H"
		//Info<<" after p_tmp, p "<<endl;for (i=0;i<16;i++) {Info<<p_tmp[i]<<" "<<p[i]<<endl;} 
		resPicard = gMax((mag(p-p_tmp)/atmPa*1e3)->internalField());Info<<"res Pic "<<resPicard<<endl;
		if (iterPicard == maxIterPicard){ break; }
		}  // end picard iter
	Info << "Picard nb iterations : "<<iterPicard<<endl;
	if (!std::isfinite(resPicard) || resPicard > tolPicard)
    {
        FatalErrorInFunction << "Two-phase Picard solve failed after accepted time "
            << presentTime << "; rejected step was not written" << exit(FatalError);
    }
	else if (iterPicard <= nIterStability) {deltaTFact = 1.2;}
	newDeltaT = min(deltaTFact*runTime.deltaTValue(),maxDeltaT);
    }
	
	else 
	{
    #include "flow/pSEqn.H"
	//#include "CoatsNo.H"
	volScalarField::Internal dsw_tmp = mag(sw-sw.oldTime());
	for (j=0; j<nxyz;j++) {if (bcPS[j]==0) {dsw_tmp[j]=0;} }
	dsw= gMax(dsw_tmp)/average(sw).value(); // cannot do directly linne aboe and that one
	scalar ratio = dswmax/(dsw+SMALL);
	deltaTFact = max(min(ratio,1.2),0.1);
	newDeltaT = min(deltaTFact*runTime.deltaTValue(),newDeltaT);
	}
	Info<<" dswmax "<<dswmax<<" ndetlaT "<<newDeltaT<<endl;
}
else if (flowType != 0) // flowType=0 no flow
{
   Info <<"in simple flow "<<endl;
   #include "flow/hEqn.H"
	newDeltaT = min(maxDeltaT, 1.4*newDeltaT);
}
Info<<" deltaTFact " <<deltaTFact<<" maxDeltaT "<<maxDeltaT<<" newdeltat "<<newDeltaT<<endl;

Uw = fvc::reconstruct(phiw); // This is a true darcy velocity (flux divided by surface even in unconfined)
