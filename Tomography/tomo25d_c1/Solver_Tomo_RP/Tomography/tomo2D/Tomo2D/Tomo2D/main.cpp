//
//  main.cpp
//  Tomo2D
//
//  Created by Roman Pevzner on 20/11/2014.
//  Copyright (c) 2014 Curtin University. All rights reserved.
//

#include <iostream>
#include "c_func.h"
#include "Pick.h"
#include "Beam.h"
#include "Grid.h"
#include "Tomo.h"
#include <string.h>


int main(int argc, const char * argv[]) {
    // insert code here...
    std::cout << "Hello, World!\n";
    CF_Reset_Timer();
    CF_Notify("At least something is working!");
    
    if (argc == 1)
    {
        CF_Notify("Usage: Tomo2D mode ...");
        CF_Notify("mode = d(irect) or i(nverse)");
        return 0;
        
    }
    else
    {
        //std::cout << argv[1];
        if (!strcmp(argv[1], "d"))
        {
            //direct preoblem
            CF_Notify("Direct problem mode\n");
            CTomo t;
            if (argc != 6)
            {
                printf("\nTomo2D d initial_pck_file.pck velocity_model.grd result.pck cmode\n");
                printf("\ncmode - 0 - attenuation, 1 - sound speed");
                return 0;
            }
            else
            {
                if (atoi(argv[5]) == 0)
                    t.Main_direct_Att(argv[2],argv[3],argv[4]);
                else
                    t.Main_direct(argv[2],argv[3],argv[4]);
            };
            
            
            return 0;
        }
        else if (!strcmp(argv[1], "i"))
        {
            CF_Notify("Inverse problem mode\n");
            if (argc != 7)
            {
                CF_Notify("Tomo2D i file.pck file.vel file.res tolerance max_vel_change");
                return 0;
            }
            else
            {
                CTomo t;
                CPick pick;
                CGrid grdVel;
                if (!pick.ReadFromFile(argv[2]))
                {
                    CF_Notify("Error loading initial pick");
                    return 1;
                };
                
                if (!grdVel.ReadFromFile(argv[3]))
                {
                    CF_Notify("Error loading initial velocity model");
                    return 0;
                };
                
                
                t.Main(argv[2], argv[3], NULL, argv[4], atof(argv[5]), 30, 1e5);
               // t.SetTomoType (TOMO_SOUND_SPEED);
                
               
               // tomo->Run(&pick,&grdVel,atof(argv[4]),atof(argv[5]));
                
                
                grdVel.FastWriteDSBB(argv[3]);
            
            };
            
            return 0;
        
           
        }
        else if (!strcmp(argv[1], "id"))
        {
            CF_Notify("Inverse differential problem mode\n");
            return 0;
        }
        else
        {
            CF_Notify("Some other strage mode... exiting");
            return 1;
        }
    }
    
    char * s = new char[40];
    
    sprintf(s,"QQ");
    CF_Notify(s);
    delete s;
    //CF_Notify(s);
    
    return 0;
}
